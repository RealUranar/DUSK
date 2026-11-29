"""lcov file of llvm-cov -> docs/coverage.md: lines and functions reached per source file of src/ and include/dusk/,
and every range of lines that no test executes, with its first line of code.
    python -I tools/coverage_summary.py <dusk.lcov> <repository root> <out.md>      (called by tools/coverage.ps1)"""
import sys
from pathlib import Path


def main(lcov, root, out):
    root = Path(root).resolve()
    files, cur = {}, None
    for s in Path(lcov).read_text(encoding="utf-8-sig", errors="replace").splitlines():
        if s.startswith("SF:"):
            p = Path(s[3:])
            try:
                rel = p.resolve().relative_to(root).as_posix()
            except ValueError:
                rel = ""
            cur = files.setdefault(rel, {"lines": {}, "fn": {}, "br": {}}) if rel.startswith(("src/", "include/dusk/")) else None
        elif cur is not None and s.startswith("BRDA:"):  # line, block, branch, taken ('-': the line never ran)
            n, blk, br, c = s[5:].split(",")
            key = (int(n), blk, br)
            cur["br"][key] = max(cur["br"].get(key, 0), 0 if c == "-" else int(c))
        elif cur is not None and s.startswith("DA:"):
            n, c = s[3:].split(",")[:2]
            cur["lines"][int(n)] = max(cur["lines"].get(int(n), 0), int(c))
        elif cur is not None and s.startswith("FNDA:"):
            c, name = s[5:].split(",", 1)
            cur["fn"][name] = max(cur["fn"].get(name, 0), int(c))
    rows, detail, branches, tl, th = [], [], [], 0, 0
    for rel in sorted(files):
        f = files[rel]
        n, hit = len(f["lines"]), sum(1 for c in f["lines"].values() if c)
        if not n:
            continue
        tl, th = tl + n, th + hit
        fh = sum(1 for c in f["fn"].values() if c)
        bh = sum(1 for c in f["br"].values() if c)
        rows.append(f"| `{rel}` | {hit}/{n} | {100 * hit / n:.1f} | {fh}/{len(f['fn'])} | {bh}/{len(f['br'])} |")
        # a reached line with a branch side never taken (an `if` that was always true, a loop that never ran, ...)
        half = sorted({k[0] for k, c in f["br"].items() if not c and f["lines"].get(k[0])})
        if half:
            branches.append(f"- `{rel}`: " + ", ".join(map(str, half)))
        src = (root / rel).read_text(encoding="utf-8", errors="replace").splitlines()
        miss, ranges = sorted(k for k, c in f["lines"].items() if not c), []
        for k in miss:  # consecutive instrumented lines form one range (lines without code in between do not split it)
            if ranges and not any(f["lines"].get(j) for j in range(ranges[-1][1] + 1, k)):
                ranges[-1][1] = k
            else:
                ranges.append([k, k])
        if ranges:
            detail.append(f"\n### `{rel}` ({n - hit} lines not reached)\n")
            detail += [f"- {a}-{b}: `{src[a - 1].strip()[:110]}`" if a <= len(src) else f"- {a}-{b}" for a, b in ranges]
    text = ["# Test coverage (llvm-cov, source-based; `tools\\coverage.ps1`)\n",
            "Whole test suite, fast and slow labels, one Windows run. A line counts as reached when any test executes it;",
            "that says nothing about whether its result is checked. Templates and inline functions count once per file.\n",
            f"Total: {th}/{tl} lines = {100 * th / max(tl, 1):.1f} %.\n",
            "| file | lines reached | % | functions reached | branch sides taken |", "|---|---|---|---|---|", *rows,
            "\n## Lines no test reaches\n", *detail,
            "\n## Reached lines with a branch side never taken (line numbers)\n", *branches]
    Path(out).write_text("\n".join(text) + "\n", encoding="utf-8")
    print(f"total {th}/{tl} lines = {100 * th / max(tl, 1):.1f} %, {len(rows)} files -> {out}")


if __name__ == "__main__":
    main(*sys.argv[1:4])
