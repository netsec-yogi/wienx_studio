/**
 * Subsequence match of `query` in `text`, case-insensitive. Returns null when
 * the characters of the query do not occur in order; otherwise a score where
 * lower is better (contiguous matches and matches at word starts win).
 */
export function fuzzyScore(query: string, text: string): number | null {
  const needle = query.trim().toLowerCase();
  if (needle.length === 0) return 0;
  const haystack = text.toLowerCase();
  let score = 0;
  let position = 0;
  let previous = -1;
  for (const char of needle) {
    if (char === " ") continue;
    const found = haystack.indexOf(char, position);
    if (found === -1) return null;
    const wordStart = found === 0 || haystack[found - 1] === " ";
    if (found !== previous + 1) score += wordStart ? 1 : 3 + Math.min(found - position, 10);
    previous = found;
    position = found + 1;
  }
  return score + haystack.length / 1000;
}

export interface Searchable {
  title: string;
  keywords?: string;
}

/** Items matching the query, best first; original order is kept for an empty query. */
export function fuzzyFilter<T extends Searchable>(items: readonly T[], query: string): T[] {
  if (query.trim().length === 0) return [...items];
  const scored: { item: T; score: number; index: number }[] = [];
  items.forEach((item, index) => {
    const title = fuzzyScore(query, item.title);
    const extra = item.keywords === undefined ? null : fuzzyScore(query, item.keywords);
    const score = title ?? (extra === null ? null : extra + 5);
    if (score !== null) scored.push({ item, score, index });
  });
  scored.sort((x, y) => x.score - y.score || x.index - y.index);
  return scored.map((entry) => entry.item);
}
