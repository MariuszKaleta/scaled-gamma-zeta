"""Audit round 10 / a01: labels, refs, cites across the monograph files.

Read-only: writes nothing into the repository except this script's own stdout.
"""
import re
import os
import sys
import io
from collections import defaultdict, Counter

sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
MAIN_FILES = ["main.tex", "ch1_master.tex", "ch2_zst.tex", "ch3_prob.tex", "app_tables.tex", "bibliography.tex"]


def strip_comments(line):
    # remove unescaped % comments
    out = []
    i = 0
    while i < len(line):
        c = line[i]
        if c == "\\" and i + 1 < len(line):
            out.append(line[i:i + 2])
            i += 2
            continue
        if c == "%":
            break
        out.append(c)
        i += 1
    return "".join(out)


def read_lines(fn):
    with open(os.path.join(ROOT, fn), encoding="utf-8", errors="replace") as f:
        return f.read().split("\n")


texts = {fn: read_lines(fn) for fn in MAIN_FILES}

# --- does main.tex input/include/ref anything from supplementary/? ---
print("=" * 78)
print("INPUT/INCLUDE statements in the 6 main files")
for fn in MAIN_FILES:
    for ln, raw in enumerate(texts[fn], 1):
        line = strip_comments(raw)
        for m in re.finditer(r"\\(input|include|includegraphics|bibliography|addbibresource)\b\s*\{([^}]*)\}", line):
            print(f"  {fn}:{ln}: \\{m.group(1)}{{{m.group(2)}}}")

# --- labels ---
labels = defaultdict(list)  # label -> [(file, line)]
label_env = {}  # (file,line) -> environment name preceding it (heuristic)
for fn in MAIN_FILES:
    for ln, raw in enumerate(texts[fn], 1):
        line = strip_comments(raw)
        for m in re.finditer(r"\\label\{([^}]*)\}", line):
            labels[m.group(1)].append((fn, ln))

print("=" * 78)
print(f"Total labels: {len(labels)} (distinct), {sum(len(v) for v in labels.values())} occurrences")
dups = {k: v for k, v in labels.items() if len(v) > 1}
print("Duplicate labels:")
if not dups:
    print("  none")
for k, v in sorted(dups.items()):
    print(f"  {k}: {v}")

# --- refs ---
ref_re = re.compile(r"\\(ref|eqref|pageref|autoref|cref|Cref|vref)\s*\{([^}]*)\}")
refs = defaultdict(list)
for fn in MAIN_FILES:
    for ln, raw in enumerate(texts[fn], 1):
        line = strip_comments(raw)
        for m in ref_re.finditer(line):
            for key in m.group(2).split(","):
                key = key.strip()
                refs[key].append((fn, ln, m.group(1)))

dangling = {k: v for k, v in refs.items() if k not in labels}
unused = sorted(k for k in labels if k not in refs)
print("=" * 78)
print(f"Total distinct ref keys: {len(refs)}; dangling: {len(dangling)}; unused labels: {len(unused)}")
print("Dangling references:")
if not dangling:
    print("  none")
for k, v in sorted(dangling.items()):
    print(f"  {k}: {v}")
print("Unused labels (defined, never referenced):")
if not unused:
    print("  none")
for k in unused:
    print(f"  {k}: {labels[k]}")

# --- cite ---
cite_re = re.compile(r"\\cite[pt]?\s*(?:\[[^\]]*\])?\s*\{([^}]*)\}")
cites = defaultdict(list)
for fn in MAIN_FILES:
    for ln, raw in enumerate(texts[fn], 1):
        line = strip_comments(raw)
        for m in cite_re.finditer(line):
            for key in m.group(1).split(","):
                key = key.strip()
                cites[key].append((fn, ln))

bibitems = []
for ln, raw in enumerate(texts["bibliography.tex"], 1):
    for m in re.finditer(r"\\bibitem(?:\[[^\]]*\])?\s*\{([^}]*)\}", strip_comments(raw)):
        bibitems.append((m.group(1), ln))
bibset = {k for k, _ in bibitems}
print("=" * 78)
print(f"bibitems: {len(bibitems)}; distinct cite keys: {len(cites)}")
no_bib = sorted(k for k in cites if k not in bibset)
uncited = sorted(k for k in bibset if k not in cites)
print("Cite keys with no bibitem:")
if not no_bib:
    print("  none")
for k in no_bib:
    print(f"  {k}: {cites[k]}")
print("Bibitems never cited in the 6 main files:")
if not uncited:
    print("  none")
for k in uncited:
    print(f"  {k} (bibliography.tex:{dict(bibitems)[k]})")
dupbibs = [k for k, c in Counter(k for k, _ in bibitems).items() if c > 1]
print("Duplicate bibitem keys:", dupbibs if dupbibs else "none")

# --- \cite with a key but the label appears also as a \ref (common slip) ---
print("=" * 78)
print("Cross-check: any \\ref key that equals a bibitem key (should be \\cite)?")
cross = [k for k in refs if k in bibset]
print("  ", cross if cross else "none")
print("Cross-check: any \\cite key that equals a label (should be \\ref)?")
cross2 = [k for k in cites if k in labels]
print("  ", cross2 if cross2 else "none")

# --- cites per chapter, for the bibliography task ---
print("=" * 78)
print("Citation counts per key (file:count)")
for k in sorted(cites, key=lambda k: -len(cites[k])):
    byfile = Counter(f for f, _ in cites[k])
    print(f"  {k}: {dict(byfile)}")

# --- supplementary: does any supplementary note get \\ref'd from main files? ---
print("=" * 78)
print("Any \\ref to a label defined only in supplementary/?")
supp_labels = {}
for dp, _, fs in os.walk(os.path.join(ROOT, "supplementary")):
    for f in fs:
        if f.endswith(".tex"):
            p = os.path.join(dp, f)
            with open(p, encoding="utf-8", errors="replace") as fh:
                for ln, raw in enumerate(fh, 1):
                    for m in re.finditer(r"\\label\{([^}]*)\}", strip_comments(raw)):
                        supp_labels.setdefault(m.group(1), []).append((os.path.relpath(p, ROOT), ln))
in_supp = {k: supp_labels[k] for k in dangling if k in supp_labels}
print("  ", in_supp if in_supp else "none")
# do supplementary notes share label names with main? (harmless, separate documents, but note)
shared = sorted(set(labels) & set(supp_labels))
print(f"Labels shared between main and supplementary (separate documents; informational only): {len(shared)}")

# --- are the uncited bibitems cited in the supplementary notes? (informational) ---
print("=" * 78)
print("Are the 8 uncited bibitems cited anywhere under supplementary/?")
supp_cites = defaultdict(list)
for dp, _, fs in os.walk(os.path.join(ROOT, "supplementary")):
    for f in fs:
        if f.endswith(".tex"):
            p = os.path.join(dp, f)
            with open(p, encoding="utf-8", errors="replace") as fh:
                for ln, raw in enumerate(fh, 1):
                    for m in cite_re.finditer(strip_comments(raw)):
                        for key in m.group(1).split(","):
                            supp_cites[key.strip()].append((os.path.relpath(p, ROOT), ln))
for k in uncited:
    print(f"  {k}: {supp_cites.get(k, 'not cited anywhere')}")
print("Cite keys used in supplementary notes that have no bibitem in bibliography.tex (informational, notes have own refs):")
for k in sorted(supp_cites):
    if k not in bibset:
        print(f"  {k}: {sorted(set(f for f,_ in supp_cites[k]))}")

# --- \path / \texttt file mentions in main.tex: check the files exist ---
print("=" * 78)
print("Repository files mentioned via \\path{...} / \\texttt{...} in main.tex - existence check")
for ln, raw in enumerate(texts["main.tex"], 1):
    line = strip_comments(raw)
    for m in re.finditer(r"\\(?:path|texttt)\{([^}]*)\}", line):
        s = m.group(1).replace("\\_", "_").replace("\\", "/")
        if "/" in s or s.endswith((".py", ".md", ".tex")):
            exists = os.path.exists(os.path.join(ROOT, s)) or os.path.isdir(os.path.join(ROOT, s))
            print(f"  main.tex:{ln}: {s} -> {'EXISTS' if exists else 'MISSING'}")
