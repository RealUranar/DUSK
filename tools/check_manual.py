#!/usr/bin/env python3
"""Runs the examples of the manual (docs/manual) as its pages print them and compares the results.

    python3 tools/check_manual.py --bin build/release [--lib build/release/tests/libdusk_py.so] [page.md ...]

What the script expects of a page:
- The page 05-name.md has its files in examples/05-name. Commands run there, in a copy of examples, in the order of the page.
- A block below a paragraph that links to one of these files is that file, to the letter. Every file is linked on the page. A link leads to a file that is there, and to a heading that it has.
- A block `sh` is run, line by line; a block `bash` is only shown. A command that fails fails the page.
- A file *.out is what the block `sh` before it prints, shortened: a line "..." stands for any number of lines, "..."
  within a line for any text; the beginning and the end may be missing. Numbers are rounded; the computed one may differ by 5 in the last digit shown. Whole
  numbers have to be equal, from 100 on they may differ by 1.
--keep DIR leaves the copies with all results in DIR, for tools/manual_pictures.py. Without --lib the Python snippets that need the library are left out. Exit code 0: all pages pass.
"""
import argparse
import os
import re
import shutil
import subprocess
import sys
import tempfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MANUAL = os.path.join(ROOT, "docs", "manual")
NUMBER = r"[-+]?\d+(?:\.\d+)?(?:[eE][-+]?\d+)?"


def tolerance(shown):
    mantissa, _, exponent = shown.lower().partition("e")
    if "." not in mantissa and not exponent:
        return 1 if abs(int(shown)) >= 100 else 0
    return 5.01 * 10 ** (int(exponent or 0) - len(mantissa.partition(".")[2]))


def same(shown, printed):
    """Whether the line of the page is the printed one."""
    shown, printed = " ".join(shown.split()), " ".join(printed.split())
    parts = re.split("(%s|\\.\\.\\.)" % NUMBER, shown)
    numbers = [p for p in parts[1::2] if p != "..."]
    pattern = "".join(re.escape(p) if i % 2 == 0 else ".*?" if p == "..." else "(%s)" % NUMBER for i, p in enumerate(parts))
    m = re.fullmatch(pattern, printed)
    return bool(m) and all(abs(float(a) - float(b)) <= tolerance(a) for a, b in zip(numbers, m.groups()))


def compare(shown, printed):
    """None, or the first line of the page that was not printed."""
    printed, at, skip = printed.splitlines(), 0, True
    for line in shown.splitlines():
        if line.strip() == "...":
            skip = True
            continue
        while skip and at < len(printed) and not same(line, printed[at]):
            at += 1
        if at >= len(printed) or not same(line, printed[at]):
            return "expected '%s', printed '%s'" % (line.strip(), printed[at].strip() if at < len(printed) and not skip else "...")
        at, skip = at + 1, False
    return None


def headings(path):
    """The names GitHub gives to the headings of a Markdown file."""
    return [re.sub(r"[^\w\- ]", "", h.lower()).replace(" ", "-") for h in re.findall(r"(?m)^#+ (.+?)\s*$", open(path, encoding="utf-8").read())]


def check(page, env, lib, keep):
    """Problems of one page."""
    name = os.path.basename(page)[:-3]
    folder = os.path.join(MANUAL, "examples", name)
    text = open(page, encoding="utf-8").read()
    bad, output, linked = [], "", set()
    for target, part in re.findall(r"\]\(([^)#:]+)(?:#([^)]*))?\)", re.sub(r"(?ms)^```.*?^```", "", text)):
        if not os.path.exists(os.path.join(MANUAL, target)):
            bad.append("link to %s, which is not there" % target)
        elif part and part not in headings(os.path.join(MANUAL, target)):
            bad.append("link to the part '%s' of %s, which is not there" % (part, target))
        if target.startswith("examples/"):
            linked.add(os.path.basename(target))
    with tempfile.TemporaryDirectory() as tmp:
        wd = os.path.join(keep or tmp, name)
        if os.path.isdir(folder):
            shutil.copytree(os.path.join(MANUAL, "examples"), keep or tmp, dirs_exist_ok=True)
            bad += ["%s is not on the page" % f for f in sorted(set(os.listdir(folder)) - linked)]
        for m in re.finditer(r"(?ms)^```(\w*)\n(.*?)^```", text):
            language, block = m.groups()
            link = re.findall(r"\((examples/[^)]+)\)", text[:m.start()].rstrip().split("\n\n")[-1])  # the paragraph above
            if language not in ("sh", "bash") and link and os.path.exists(os.path.join(MANUAL, link[-1])):
                if block != open(os.path.join(MANUAL, link[-1]), encoding="utf-8").read():
                    bad.append("the block is not %s" % link[-1])
                if link[-1].endswith(".out") and output is not None:
                    wrong = compare(block, output)
                    bad += ["%s: %s" % (link[-1], wrong)] if wrong else []
            elif language not in ("sh", "bash"):
                bad.append("a block without a file: " + block.split("\n")[0])
            if language != "sh":
                continue
            output = ""
            for command in block.splitlines():
                script = re.match(r"python3 (\S+\.py)", command)
                if script and not lib and "dusk_ctypes" in open(os.path.join(wd, script.group(1))).read():
                    print("%s: left out, no shared library: %s" % (name, command))
                    output = None
                    break
                r = subprocess.run(command.replace("python3", '"%s"' % sys.executable, 1) if command.startswith("python3") else command,
                                   shell=True, cwd=wd, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
                output += r.stdout
                print("%s: %s" % (name, command), flush=True)
                if r.returncode:
                    bad.append("exit code %d of '%s': %s" % (r.returncode, command, r.stdout.strip()[-300:]))
    return bad


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--bin", required=True, help="directories of dusk_cli and of the compiled snippets, comma separated")
    ap.add_argument("--lib", default="", help="the shared library")
    ap.add_argument("--keep", default="", help="leave the results in this folder")
    ap.add_argument("pages", nargs="*", help="default: all")
    args = ap.parse_args()
    env = dict(os.environ, PYTHONPATH=os.path.join(ROOT, "examples", "python_ctypes"), PYTHONDONTWRITEBYTECODE="1",
               DUSK_LIB=os.path.abspath(args.lib) if args.lib else "")
    env["PATH"] = os.pathsep.join([os.path.abspath(d) for d in args.bin.split(",")] + [env.get("PATH", "")])
    pages = args.pages or [os.path.join(MANUAL, f) for f in sorted(os.listdir(MANUAL)) if f.endswith(".md")]
    failed = 0
    for page in pages:
        bad = check(page, env, args.lib, os.path.abspath(args.keep) if args.keep else "")
        failed += bool(bad)
        for b in bad:
            print("FAIL %s: %s" % (os.path.basename(page), b))
    print("%d of %d pages pass" % (len(pages) - failed, len(pages)))
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
