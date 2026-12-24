//! The project store.

use crate::{io, now, write_atomic, Error, Result, Settings};
use rusqlite::{params, Connection, OptionalExtension};
use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};
use std::path::{Path, PathBuf};
use std::sync::Mutex;
use wienx_structure::Structure;

/// Version of the database layout and of the project files.
pub const SCHEMA_VERSION: u32 = 1;

/// A project as listed.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Project {
    /// Identifier (UUID).
    pub id: String,
    /// Name.
    pub name: String,
    /// Material or system studied.
    pub material: String,
    /// Free description.
    pub description: String,
    /// Folder of the project.
    pub path: String,
    /// Creation time.
    pub created_at: String,
    /// Time of the last change.
    pub modified_at: String,
    /// Whether the project is archived.
    pub archived: bool,
    /// Whether a structure is stored.
    pub has_structure: bool,
    /// Cell contents of the stored structure.
    pub formula: Option<String>,
    /// Number of atoms of the stored structure.
    pub site_count: Option<usize>,
    /// Number of calculations; always 0 until calculations exist.
    pub calculation_count: usize,
}

/// Changes to a project; absent fields stay as they are.
#[derive(Debug, Clone, Default, PartialEq, Deserialize)]
#[serde(deny_unknown_fields)]
#[allow(missing_docs)]
pub struct Update {
    pub name: Option<String>,
    pub material: Option<String>,
    pub description: Option<String>,
    pub archived: Option<bool>,
}

#[derive(Serialize, Deserialize)]
struct ProjectFile {
    schema: u32,
    id: String,
    name: String,
    material: String,
    description: String,
    created_at: String,
}

#[derive(Serialize, Deserialize)]
struct StructureFile {
    schema: u32,
    units: String,
    structure: Structure,
}

/// Projects and settings below one data directory.
#[derive(Debug)]
pub struct Store {
    home: PathBuf,
    db: Mutex<Connection>,
}

fn clean_name(name: &str) -> Result<String> {
    let name = name.trim();
    if name.is_empty() {
        return Err(Error::Invalid("the project name must not be empty".into()));
    }
    if name.chars().count() > 120 || name.chars().any(char::is_control) {
        return Err(Error::Invalid(
            "the project name must have at most 120 characters and no control characters".into(),
        ));
    }
    Ok(name.to_string())
}

/// Folder name: letters, digits, `-` and `_` of the project name, then the start of the id.
fn folder_name(name: &str, id: &str) -> String {
    let mut slug: String = name
        .chars()
        .map(|c| {
            if c.is_ascii_alphanumeric() || c == '-' || c == '_' {
                c
            } else {
                '-'
            }
        })
        .take(40)
        .collect();
    slug = slug.trim_matches('-').to_string();
    format!("{}-{}", if slug.is_empty() { "project" } else { &slug }, &id[..8])
}

fn copy_tree(from: &Path, to: &Path) -> std::io::Result<()> {
    std::fs::create_dir_all(to)?;
    for entry in std::fs::read_dir(from)? {
        let entry = entry?;
        let target = to.join(entry.file_name());
        if entry.file_type()?.is_dir() {
            copy_tree(&entry.path(), &target)?;
        } else if entry.file_type()?.is_file() {
            std::fs::copy(entry.path(), target)?;
        }
    }
    Ok(())
}

impl Store {
    /// Open the store in `home`, creating the directory and database if needed.
    ///
    /// # Errors
    /// If the directory cannot be used or the database was written by a newer WienX.
    pub fn open(home: &Path) -> Result<Self> {
        for d in [home.to_path_buf(), home.join("projects"), home.join("trash")] {
            std::fs::create_dir_all(&d).map_err(io(&d))?;
        }
        let db = Connection::open(home.join("wienx.sqlite"))?;
        db.execute_batch(
            "CREATE TABLE IF NOT EXISTS meta (key TEXT PRIMARY KEY, value TEXT NOT NULL);
             CREATE TABLE IF NOT EXISTS projects (
                 id TEXT PRIMARY KEY, name TEXT NOT NULL, material TEXT NOT NULL, description TEXT NOT NULL,
                 folder TEXT NOT NULL UNIQUE, created_at TEXT NOT NULL, modified_at TEXT NOT NULL,
                 archived INTEGER NOT NULL DEFAULT 0, formula TEXT, site_count INTEGER);",
        )?;
        let stored: Option<String> = db
            .query_row("SELECT value FROM meta WHERE key = 'schema'", [], |r| r.get(0))
            .optional()?;
        match stored.as_deref().map(str::parse::<u32>) {
            None => {
                db.execute(
                    "INSERT INTO meta (key, value) VALUES ('schema', ?1)",
                    params![SCHEMA_VERSION.to_string()],
                )?;
            }
            Some(Ok(v)) if v == SCHEMA_VERSION => {}
            Some(other) => {
                return Err(Error::Damaged(format!(
                    "the database in {} has schema {:?}; this WienX understands schema {SCHEMA_VERSION}",
                    home.display(),
                    other.ok()
                )))
            }
        }
        Ok(Self {
            home: home.to_path_buf(),
            db: Mutex::new(db),
        })
    }

    /// The data directory.
    pub fn home(&self) -> &Path {
        &self.home
    }

    /// Folder that holds the project folders.
    pub fn projects_dir(&self) -> PathBuf {
        self.home.join("projects")
    }

    fn db(&self) -> Result<std::sync::MutexGuard<'_, Connection>> {
        self.db
            .lock()
            .map_err(|_| Error::Damaged("the database connection was left unusable by an earlier failure".into()))
    }

    fn settings_path(&self) -> PathBuf {
        self.home.join("settings.toml")
    }

    /// Current settings.
    ///
    /// # Errors
    /// If the settings file is unreadable.
    pub fn settings(&self) -> Result<Settings> {
        Settings::load(&self.settings_path())
    }

    /// Replace the settings.
    ///
    /// # Errors
    /// If they are invalid or cannot be written.
    pub fn save_settings(&self, settings: &Settings) -> Result<()> {
        settings.save(&self.settings_path())
    }

    fn row(&self, r: &rusqlite::Row<'_>) -> rusqlite::Result<Project> {
        let folder: String = r.get("folder")?;
        let path = self.projects_dir().join(&folder);
        let site_count: Option<i64> = r.get("site_count")?;
        Ok(Project {
            id: r.get("id")?,
            name: r.get("name")?,
            material: r.get("material")?,
            description: r.get("description")?,
            created_at: r.get("created_at")?,
            modified_at: r.get("modified_at")?,
            archived: r.get::<_, i64>("archived")? != 0,
            has_structure: path.join("structure/structure.json").is_file(),
            formula: r.get("formula")?,
            site_count: site_count.and_then(|n| usize::try_from(n).ok()),
            calculation_count: 0,
            path: path.display().to_string(),
        })
    }

    /// All projects, most recently changed first.
    ///
    /// # Errors
    /// On database failure.
    pub fn list(&self) -> Result<Vec<Project>> {
        let db = self.db()?;
        let mut statement = db.prepare("SELECT * FROM projects ORDER BY modified_at DESC, name")?;
        let rows = statement.query_map([], |r| self.row(r))?;
        Ok(rows.collect::<rusqlite::Result<Vec<_>>>()?)
    }

    /// One project.
    ///
    /// # Errors
    /// [`Error::NotFound`] if there is none with this id.
    pub fn get(&self, id: &str) -> Result<Project> {
        let db = self.db()?;
        db.query_row("SELECT * FROM projects WHERE id = ?1", params![id], |r| self.row(r))
            .optional()?
            .ok_or_else(|| Error::NotFound(format!("project {id}")))
    }

    fn write_project_file(&self, p: &Project) -> Result<()> {
        let file = ProjectFile {
            schema: SCHEMA_VERSION,
            id: p.id.clone(),
            name: p.name.clone(),
            material: p.material.clone(),
            description: p.description.clone(),
            created_at: p.created_at.clone(),
        };
        let text = toml::to_string_pretty(&file).map_err(|e| Error::Invalid(e.to_string()))?;
        write_atomic(&Path::new(&p.path).join("project.toml"), text.as_bytes())
    }

    /// Create a project with an empty folder.
    ///
    /// # Errors
    /// If the name is empty or the folder cannot be created.
    pub fn create(&self, name: &str, material: &str, description: &str) -> Result<Project> {
        let name = clean_name(name)?;
        let id = uuid::Uuid::new_v4().to_string();
        let folder = folder_name(&name, &id);
        let path = self.projects_dir().join(&folder);
        std::fs::create_dir_all(path.join("structure")).map_err(io(&path))?;
        let time = now();
        self.db()?.execute(
            "INSERT INTO projects (id, name, material, description, folder, created_at, modified_at) VALUES (?1, ?2, ?3, ?4, ?5, ?6, ?6)",
            params![id, name, material.trim(), description.trim(), folder, time],
        )?;
        let project = self.get(&id)?;
        self.write_project_file(&project)?;
        Ok(project)
    }

    /// Change name, material, description or archive state.
    ///
    /// # Errors
    /// If the project does not exist or the new name is empty.
    pub fn update(&self, id: &str, update: &Update) -> Result<Project> {
        let current = self.get(id)?;
        let name = update
            .name
            .as_deref()
            .map(clean_name)
            .transpose()?
            .unwrap_or(current.name);
        self.db()?.execute(
            "UPDATE projects SET name = ?2, material = ?3, description = ?4, archived = ?5, modified_at = ?6 WHERE id = ?1",
            params![
                id,
                name,
                update.material.as_deref().map_or(current.material.as_str(), str::trim),
                update.description.as_deref().map_or(current.description.as_str(), str::trim),
                i64::from(update.archived.unwrap_or(current.archived)),
                now()
            ],
        )?;
        let project = self.get(id)?;
        self.write_project_file(&project)?;
        Ok(project)
    }

    /// Move the project folder to the trash and forget the project. Returns the new folder.
    ///
    /// # Errors
    /// If the project does not exist or the folder cannot be moved.
    pub fn delete(&self, id: &str) -> Result<PathBuf> {
        let project = self.get(id)?;
        let from = PathBuf::from(&project.path);
        let stamp = now().replace([':', '.'], "-");
        let to = self.home.join("trash").join(format!(
            "{}-{stamp}",
            from.file_name().and_then(|n| n.to_str()).unwrap_or("project")
        ));
        if from.exists() {
            std::fs::rename(&from, &to).map_err(io(&from))?;
        }
        self.db()?.execute("DELETE FROM projects WHERE id = ?1", params![id])?;
        Ok(to)
    }

    /// Copy a project, files included, under a new name.
    ///
    /// # Errors
    /// If the project does not exist, the name is empty or files cannot be copied.
    pub fn duplicate(&self, id: &str, name: &str) -> Result<Project> {
        let source = self.get(id)?;
        let copy = self.create(name, &source.material, &source.description)?;
        copy_tree(Path::new(&source.path), Path::new(&copy.path)).map_err(io(Path::new(&copy.path)))?;
        self.write_project_file(&copy)?;
        self.db()?.execute(
            "UPDATE projects SET formula = ?2, site_count = ?3 WHERE id = ?1",
            params![copy.id, source.formula, source.site_count.map(|n| n as i64)],
        )?;
        self.get(&copy.id)
    }

    /// Store the structure of a project. `formula` is recorded for listings.
    ///
    /// # Errors
    /// If the project does not exist or files cannot be written.
    pub fn save_structure(&self, id: &str, structure: &Structure, formula: &str) -> Result<Project> {
        let project = self.get(id)?;
        let dir = Path::new(&project.path).join("structure");
        std::fs::create_dir_all(&dir).map_err(io(&dir))?;
        let file = StructureFile {
            schema: SCHEMA_VERSION,
            units: "angstrom, fractional coordinates".into(),
            structure: structure.clone(),
        };
        let text = serde_json::to_string_pretty(&file).map_err(|e| Error::Invalid(e.to_string()))?;
        write_atomic(&dir.join("structure.json"), text.as_bytes())?;
        write_atomic(
            &dir.join("structure.sha256"),
            format!("{:x}\n", Sha256::digest(text.as_bytes())).as_bytes(),
        )?;
        write_atomic(
            &dir.join("structure.cif"),
            wienx_structure::cif::write(structure).as_bytes(),
        )?;
        self.db()?.execute(
            "UPDATE projects SET formula = ?2, site_count = ?3, modified_at = ?4 WHERE id = ?1",
            params![id, formula, structure.sites.len() as i64, now()],
        )?;
        self.get(id)
    }

    /// The stored structure of a project, or `None` if it has none.
    ///
    /// # Errors
    /// If the project does not exist, or the file does not match its checksum or cannot be read.
    pub fn load_structure(&self, id: &str) -> Result<Option<Structure>> {
        let project = self.get(id)?;
        let dir = Path::new(&project.path).join("structure");
        let path = dir.join("structure.json");
        let text = match std::fs::read_to_string(&path) {
            Ok(t) => t,
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => return Ok(None),
            Err(e) => return Err(io(&path)(e)),
        };
        let recorded =
            std::fs::read_to_string(dir.join("structure.sha256")).map_err(io(&dir.join("structure.sha256")))?;
        if recorded.trim() != format!("{:x}", Sha256::digest(text.as_bytes())) {
            return Err(Error::Damaged(format!(
                "{} does not match its recorded SHA-256 checksum; it was changed outside WienX or is corrupted",
                path.display()
            )));
        }
        let file: StructureFile =
            serde_json::from_str(&text).map_err(|e| Error::Damaged(format!("{}: {e}", path.display())))?;
        if file.schema != SCHEMA_VERSION {
            return Err(Error::Damaged(format!(
                "{} has schema {}; this WienX understands schema {SCHEMA_VERSION}",
                path.display(),
                file.schema
            )));
        }
        Ok(Some(file.structure))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use wienx_structure::{Lattice, Site};

    fn temporary(name: &str) -> PathBuf {
        let dir = std::env::temp_dir().join(format!("wienx-test-{name}-{}", uuid::Uuid::new_v4()));
        std::fs::create_dir_all(&dir).unwrap();
        dir
    }

    fn salt() -> Structure {
        Structure {
            name: "CsCl".into(),
            lattice: Lattice {
                vectors: [[4.12, 0.0, 0.0], [0.0, 4.12, 0.0], [0.0, 0.0, 4.12]],
            },
            sites: vec![
                Site {
                    label: "Cs1".into(),
                    element: "Cs".into(),
                    fractional: [0.0; 3],
                },
                Site {
                    label: "Cl1".into(),
                    element: "Cl".into(),
                    fractional: [0.1 + 0.2, 0.5, 1.0 / 3.0],
                },
            ],
        }
    }

    #[test]
    fn projects_survive_reopening() {
        let home = temporary("reopen");
        let id = {
            let store = Store::open(&home).unwrap();
            let p = store.create("  Caesium chloride / test ", "CsCl", "first").unwrap();
            assert_eq!(p.name, "Caesium chloride / test");
            assert!(!p.has_structure && p.formula.is_none());
            let saved = store.save_structure(&p.id, &salt(), "Cs Cl").unwrap();
            assert!(saved.has_structure && saved.site_count == Some(2));
            p.id
        };
        let store = Store::open(&home).unwrap();
        let p = store.get(&id).unwrap();
        assert_eq!((p.formula.as_deref(), p.calculation_count), (Some("Cs Cl"), 0));
        // Every bit of the coordinates comes back.
        assert_eq!(store.load_structure(&id).unwrap().unwrap(), salt());
        assert!(Path::new(&p.path).join("project.toml").is_file());
        assert!(Path::new(&p.path).join("structure/structure.cif").is_file());
        std::fs::remove_dir_all(home).unwrap();
    }

    #[test]
    fn update_duplicate_delete() {
        let home = temporary("life");
        let store = Store::open(&home).unwrap();
        let a = store.create("A", "", "").unwrap();
        store.save_structure(&a.id, &salt(), "Cs Cl").unwrap();
        let renamed = store
            .update(
                &a.id,
                &Update {
                    name: Some("B".into()),
                    archived: Some(true),
                    ..Update::default()
                },
            )
            .unwrap();
        assert!(renamed.name == "B" && renamed.archived);
        assert!(matches!(
            store.update(
                &a.id,
                &Update {
                    name: Some(" ".into()),
                    ..Update::default()
                }
            ),
            Err(Error::Invalid(_))
        ));
        let copy = store.duplicate(&a.id, "C").unwrap();
        assert!(copy.id != a.id && copy.has_structure && copy.formula.as_deref() == Some("Cs Cl") && !copy.archived);
        assert_eq!(store.load_structure(&copy.id).unwrap().unwrap(), salt());
        assert_eq!(store.list().unwrap().len(), 2);
        let trashed = store.delete(&a.id).unwrap();
        assert!(trashed.join("structure/structure.json").is_file() && !Path::new(&a.path).exists());
        assert!(matches!(store.get(&a.id), Err(Error::NotFound(_))));
        assert!(matches!(store.delete("nope"), Err(Error::NotFound(_))));
        assert_eq!(store.list().unwrap().len(), 1);
        std::fs::remove_dir_all(home).unwrap();
    }

    #[test]
    fn a_changed_structure_file_is_detected() {
        let home = temporary("damage");
        let store = Store::open(&home).unwrap();
        let p = store.create("A", "", "").unwrap();
        assert!(store.load_structure(&p.id).unwrap().is_none());
        store.save_structure(&p.id, &salt(), "Cs Cl").unwrap();
        let file = Path::new(&p.path).join("structure/structure.json");
        let text = std::fs::read_to_string(&file).unwrap().replace("4.12", "4.13");
        std::fs::write(&file, text).unwrap();
        assert!(matches!(store.load_structure(&p.id), Err(Error::Damaged(_))));
        std::fs::remove_dir_all(home).unwrap();
    }

    #[test]
    fn settings_round_trip_and_are_checked() {
        let home = temporary("settings");
        let store = Store::open(&home).unwrap();
        assert_eq!(store.settings().unwrap(), Settings::default());
        let mut s = Settings {
            theme: crate::Theme::Dark,
            thread_budget: Some(8),
            onboarding_done: true,
            ..Settings::default()
        };
        store.save_settings(&s).unwrap();
        assert_eq!(store.settings().unwrap(), s);
        s.symmetry_tolerance = 0.0;
        assert!(matches!(store.save_settings(&s), Err(Error::Invalid(_))));
        std::fs::write(home.join("settings.toml"), "theme = \"dark\"\n").unwrap();
        assert_eq!(store.settings().unwrap().symmetry_tolerance, 1e-4);
        std::fs::write(home.join("settings.toml"), "theme = 7\n").unwrap();
        assert!(matches!(store.settings(), Err(Error::Damaged(_))));
        std::fs::remove_dir_all(home).unwrap();
    }

    #[test]
    fn a_newer_database_is_refused() {
        let home = temporary("schema");
        drop(Store::open(&home).unwrap());
        let db = Connection::open(home.join("wienx.sqlite")).unwrap();
        db.execute("UPDATE meta SET value = '99' WHERE key = 'schema'", [])
            .unwrap();
        drop(db);
        assert!(matches!(Store::open(&home), Err(Error::Damaged(_))));
        std::fs::remove_dir_all(home).unwrap();
    }
}
