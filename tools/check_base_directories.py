#!/usr/bin/env python3
"""check_base_directories.py -- the $BaseDirectory / $UserBaseDirectory folders.

Runs the built ./Mathilda with MATHILDA_BASE and MATHILDA_USERBASE pointing into
a scratch directory (the real ones are never touched) and checks that a start

  * creates Applications/, Autoload/ and Kernel/init.m under both, and never
    rewrites an existing init.m;
  * evaluates the system-wide Kernel/init.m and then the user's, with the
    settings saved by InitializationValue applied in between;
  * survives a base directory it cannot create and an init.m that quits,
    aborts, throws or does not parse;
  * keeps text printed by an init.m off the NDJSON protocol channel.

    make check-base-directories     (or: python3 tools/check_base_directories.py)

Exit status 1 on any failure; SKIP (exit 0) when ./Mathilda is not built.
"""

import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
MATHILDA = next((p for p in (ROOT / "Mathilda", ROOT / "Mathilda.exe") if p.exists()), None)
COMMENT = ("(* initialization file: any instruction below is executed when "
           "Mathilda is started *)\n")
failures = 0


def check(name, cond, got=None):
    global failures
    print(f"{'PASS' if cond else 'FAIL'}  {name}" + ("" if cond else f"\n      got: {got!r}"))
    if not cond:
        failures += 1


class Scratch:
    """One private pair of base directories."""

    def __init__(self, tmp, name):
        self.dir = Path(tmp) / name
        self.dir.mkdir()
        self.base = self.dir / "sys" / "Mathilda"      # missing parents, on purpose
        self.user = self.dir / "home" / ".Mathilda"

    def run(self, *args, text=None):
        env = dict(os.environ, MATHILDA_BASE=str(self.base), MATHILDA_USERBASE=str(self.user))
        return subprocess.run([str(MATHILDA), *args], input=text, env=env, cwd=self.dir,
                              capture_output=True, text=True, timeout=60)

    def script(self, code):
        f = self.dir / "script.m"
        f.write_text(code)
        return self.run("-file", str(f), text="")

    def init(self, which, code):
        f = which / "Kernel" / "init.m"
        f.parent.mkdir(parents=True, exist_ok=True)
        f.write_text(code)


def has_tree(base):
    init = base / "Kernel" / "init.m"
    return (all((base / d).is_dir() for d in ("Applications", "Autoload", "Kernel"))
            and init.is_file() and init.read_text() == COMMENT)


def main():
    if MATHILDA is None:
        print("SKIP  ./Mathilda is not built")
        return 0
    with tempfile.TemporaryDirectory() as tmp:
        s = Scratch(tmp, "option")
        s.run("--version")
        check("--version creates nothing", not s.base.exists() and not s.user.exists())
        r = s.run("--create-base-directory")
        check("--create-base-directory: the system-wide tree only",
              r.returncode == 0 and has_tree(s.base) and not s.user.exists(), r)
        r = s.run("--create-directories")
        check("--create-directories: both trees, no output",
              r.returncode == 0 and has_tree(s.user) and r.stdout + r.stderr == "", r)

        s = Scratch(tmp, "start")
        r = s.script("Print[$Path === Join[{\".\"}, Flatten[{#, FileNameJoin[{#, "
                     "\"Applications\"}]} & /@ {$UserBaseDirectory, $BaseDirectory}]]]")
        check("a start creates both trees", has_tree(s.base) and has_tree(s.user), r)
        check("$Path holds both directories and their Applications", r.stdout == "True\n", r)

        def package(base, value):
            (base / "Applications" / "MthPkg.m").write_text(
                f'BeginPackage["MthPkg`"]; mthVal = {value}; EndPackage[];\n')
        package(s.base, 1)
        use = "Needs[\"MthPkg`\"];\nPrint[MthPkg`mthVal]"
        r = s.script(use)
        check("Needs finds a package in the system-wide Applications", r.stdout == "1\n", r)
        package(s.user, 2)
        r = s.script(use)
        check("a package in the user's Applications comes first", r.stdout == "2\n", r)

        s.init(s.base, 'x = "system"; y = "system";\n')
        s.init(s.user, 'x = "user";\n')
        r = s.script("Print[{x, y}]")
        check("both init.m files run, the user's last", r.stdout == "{user, system}\n", r)
        check("an edited init.m is kept",
              (s.user / "Kernel" / "init.m").read_text() == 'x = "user";\n')

        settings = s.user / "Kernel" / "settings.m"
        s.init(s.base, "$AllowInternet = True; $RecursionLimit = 500;\n")
        s.init(s.user, "")
        r = s.script("InitializationValue[$AllowInternet] = False; "
                     "InitializationValue[$RecursionLimit] = 600; Print[$AllowInternet]")
        check("saving a setting leaves the session as it is",
              r.stdout == "True\n" and r.stderr == "" and settings.is_file(), r)
        show = "Print[{$AllowInternet, $RecursionLimit}]"
        r = s.script(show)
        check("the next start has the saved settings, over the system-wide init.m",
              r.stdout == "{False, 600}\n" and r.stderr == "", r)
        s.init(s.user, "$RecursionLimit = 700;\n")
        r = s.script(show)
        check("the user's init.m comes after the saved settings", r.stdout == "{False, 700}\n", r)
        settings.write_text('Print["run"];\n$AllowInternet = False;\n')
        r = s.script(show)
        check("code in settings.m is reported and not run",
              r.stdout == "{False, 700}\n" and "Line 1 of the settings file" in r.stderr, r)
        settings.unlink()
        s.init(s.base, "")

        for name, code in (("Quit[]", "Quit[3];"), ("Abort[]", "Abort[];"),
                           ("Throw", "Throw[1];"), ("a syntax error", "f[1, ;")):
            s.init(s.user, "before = 1;\n" + code + "\nafter = 1;\n")
            r = s.script("Print[{before, 2 + 2}]")
            check(f"{name} in init.m: reported, the session goes on",
                  r.returncode == 0 and r.stdout == "{1, 4}\n" and "init.m" in r.stderr, r)

        s.init(s.user, 'Print["hello from init"]; z = 7;\n')
        r = s.run(text='{"id":1,"expr":"z + 1"}\n{"type":"quit"}\n')
        try:
            msgs = [json.loads(line) for line in r.stdout.splitlines()]
        except ValueError:
            msgs = None
        check("pipe mode: only protocol lines on stdout, definitions kept",
              msgs is not None and any(m.get("payload") == "8" for m in msgs)
              and "hello from init" in r.stderr, r)

        s = Scratch(tmp, "blocked")
        (s.dir / "sys").write_text("a file where a directory is needed")
        r = s.script("Print[2 + 2]")
        check("a base directory that cannot be created is skipped silently",
              r.stdout == "4\n" and r.stderr == "" and has_tree(s.user), r)

    print(f"{failures} failure(s)" if failures else "all checks passed")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
