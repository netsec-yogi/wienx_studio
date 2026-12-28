import { useMemo, useRef } from "react";
import { Fold } from "../../components/ui/Panel";
import { elementColor } from "../../lib/elementColors";
import { clickMode, selectionAfterClick } from "../../lib/selection";
import type { Element, Structure } from "../../types/api";

interface StructureTreeProps {
  structure: Structure;
  elements: readonly Element[];
  selection: readonly number[];
  onSelect: (sites: number[]) => void;
}

/** The sites in the order in which the tree lists them: by species, in order of first appearance. */
export function treeOrder(structure: Structure): number[] {
  const bySpecies = new Map<string, number[]>();
  structure.sites.forEach((site, index) => {
    const list = bySpecies.get(site.element);
    if (list === undefined) bySpecies.set(site.element, [index]);
    else list.push(index);
  });
  return [...bySpecies.values()].flat();
}

/** Sites grouped by species, in order of first appearance. Ctrl+click adds or removes a site, Shift+click a range. */
export function StructureTree({ structure, elements, selection, onSelect }: StructureTreeProps) {
  const groups = useMemo(() => {
    const bySpecies = new Map<string, number[]>();
    structure.sites.forEach((site, index) => {
      const list = bySpecies.get(site.element);
      if (list === undefined) bySpecies.set(site.element, [index]);
      else list.push(index);
    });
    return [...bySpecies.entries()];
  }, [structure]);
  const names = useMemo(() => new Map(elements.map((element) => [element.symbol, element.name])), [elements]);
  const selected = new Set(selection);
  const order = useMemo(() => groups.flatMap(([, sites]) => sites), [groups]);
  const anchor = useRef<number | null>(null);

  if (structure.sites.length === 0) return <p className="muted side-pad">The cell contains no atoms. Add one in the panel on the right.</p>;

  return (
    <>
      {groups.map(([symbol, sites]) => (
        <Fold
          key={symbol}
          title={`${symbol}${names.has(symbol) ? ` — ${names.get(symbol) ?? ""}` : ""}`}
          meta={
            <>
              <span className="swatch" style={{ background: elementColor(symbol) }} aria-hidden /> {sites.length}
            </>
          }
        >
          <button type="button" className="tree__all" onClick={() => onSelect(sites)}>
            Select all {sites.length} {symbol} site{sites.length === 1 ? "" : "s"}
          </button>
          <ul className="tree">
            {sites.map((index) => {
              const site = structure.sites[index];
              if (site === undefined) return null;
              return (
                <li key={index}>
                  <button
                    type="button"
                    className="tree__site"
                    aria-pressed={selected.has(index)}
                    onClick={(event) => {
                      onSelect(selectionAfterClick(selection, [index], clickMode(event), order, anchor.current));
                      anchor.current = index;
                    }}
                  >
                    <span className="num muted">{index + 1}</span>
                    <span>{site.label || site.element}</span>
                    <span className="num muted tree__coords">{site.fractional.map((value) => value.toFixed(3)).join(" ")}</span>
                  </button>
                </li>
              );
            })}
          </ul>
        </Fold>
      ))}
    </>
  );
}
