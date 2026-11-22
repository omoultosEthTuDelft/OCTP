#!/usr/bin/env python3
"""Sync OCTP reStructuredText documentation pages and index entries into a LAMMPS tree."""

import argparse
import filecmp
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

FIX_TABLE_ENTRIES = [
    ("ordern/diffusivity", "   * :doc:`ordern/diffusivity <fix_ordern>`"),
    ("ordern/electrical/conductivity", "   * :doc:`ordern/electrical/conductivity <fix_ordern>`"),
    ("ordern/onsager", "   * :doc:`ordern/onsager <fix_ordern>`"),
    ("ordern/thermal/conductivity", "   * :doc:`ordern/thermal/conductivity <fix_ordern>`"),
    ("ordern/viscosity", "   * :doc:`ordern/viscosity <fix_ordern>`"),
]

FIX_LIST_ENTRIES = [
    (
        "ordern/diffusivity",
        "* :doc:`ordern/diffusivity <fix_ordern>` - self-diffusion MSDs via the order-n algorithm",
    ),
    (
        "ordern/electrical/conductivity",
        "* :doc:`ordern/electrical/conductivity <fix_ordern>` - electrical conductivity MSDs via the order-n algorithm",
    ),
    (
        "ordern/onsager",
        "* :doc:`ordern/onsager <fix_ordern>` - multicomponent Onsager MSDs via the order-n algorithm",
    ),
    (
        "ordern/thermal/conductivity",
        "* :doc:`ordern/thermal/conductivity <fix_ordern>` - thermal conductivity MSDs via the order-n algorithm",
    ),
    (
        "ordern/viscosity",
        "* :doc:`ordern/viscosity <fix_ordern>` - shear and bulk viscosity MSDs via the order-n algorithm",
    ),
]

COMPUTE_TABLE_ENTRIES = [
    ("dipole/charge", "   * :doc:`dipole/charge <compute_dipole_charge>`"),
    ("position", "   * :doc:`position <compute_position>`"),
]

COMPUTE_LIST_ENTRIES = [
    (
        "dipole/charge",
        "* :doc:`dipole/charge <compute_dipole_charge>` - unwrapped dipole vector with optional per-type charges and fixed-charge mode",
    ),
    (
        "position",
        "* :doc:`position <compute_position>` - legacy global unwrapped atomic positions and group masks",
    ),
]

ENTRY_RE = re.compile(r"^\s*\*\s*:doc:`([^<(`]+?)(?:\s*\([^)]*\))?\s*<[^>]+>`")


def update_index_file(filepath: Path, entries, remove: bool = False) -> bool:
    if not filepath.exists():
        return False
    lines = filepath.read_text(encoding="utf-8").splitlines(keepends=True)
    keys = {k for k, _ in entries}

    # Strip any existing OCTP lines for idempotency / clean removal
    filtered = []
    changed = False
    for line in lines:
        m = ENTRY_RE.match(line)
        if m and m.group(1).strip() in keys:
            changed = True
            continue
        filtered.append(line)

    if remove:
        if changed:
            filepath.write_text("".join(filtered), encoding="utf-8")
        return changed

    for key, new_line in entries:
        inserted = False
        for idx, line in enumerate(filtered):
            m = ENTRY_RE.match(line)
            if m and m.group(1).strip() > key:
                filtered.insert(idx, new_line + "\n")
                inserted = True
                break
        if not inserted:
            # Append after the last style entry in the file
            last_idx = -1
            for idx, line in enumerate(filtered):
                if ENTRY_RE.match(line):
                    last_idx = idx
            if last_idx >= 0:
                filtered.insert(last_idx + 1, new_line + "\n")
            else:
                filtered.append(new_line + "\n")

    new_text = "".join(filtered)
    old_text = "".join(lines)
    if new_text != old_text:
        filepath.write_text(new_text, encoding="utf-8")
        return True
    return False


def sync_docs(lammps_root: Path, octp_doc_dir: Path, remove: bool = False) -> int:
    doc_src = lammps_root / "doc" / "src"
    if not doc_src.is_dir():
        return 0

    manifest = doc_src / ".octp_doc_synced"
    old_synced = set()
    if manifest.exists():
        old_synced = {ln.strip() for ln in manifest.read_text(encoding="utf-8").splitlines() if ln.strip()}

    if remove:
        for name in sorted(old_synced):
            target = doc_src / name
            if target.exists():
                target.unlink()
                print(f"  removed doc/src/{name}")
        if manifest.exists():
            manifest.unlink()
        update_index_file(doc_src / "Commands_fix.rst", FIX_TABLE_ENTRIES, remove=True)
        update_index_file(doc_src / "fix.rst", FIX_LIST_ENTRIES, remove=True)
        update_index_file(doc_src / "Commands_compute.rst", COMPUTE_TABLE_ENTRIES, remove=True)
        update_index_file(doc_src / "compute.rst", COMPUTE_LIST_ENTRIES, remove=True)
    else:
        new_synced = []
        for rst in sorted(octp_doc_dir.glob("*.rst")):
            name = rst.name
            target = doc_src / name
            if not target.exists() or not filecmp.cmp(rst, target, shallow=False):
                if target.exists() and name not in old_synced:
                    sys.stderr.write(
                        f"ERROR: doc/src/{name} exists and is not an OCTP copy; refusing to overwrite\n"
                    )
                    return 1
                shutil.copyfile(rst, target)
                os.chmod(target, 0o644)
                print(f"  updated doc/src/{name}")
            new_synced.append(name)
            old_synced.discard(name)

        for stale in sorted(old_synced):
            target = doc_src / stale
            if target.exists():
                target.unlink()
                print(f"  removed doc/src/{stale} (no longer in OCTP doc directory)")

        manifest.write_text("\n".join(new_synced) + "\n", encoding="utf-8")

        for fname, entries in (
            ("Commands_fix.rst", FIX_TABLE_ENTRIES),
            ("fix.rst", FIX_LIST_ENTRIES),
            ("Commands_compute.rst", COMPUTE_TABLE_ENTRIES),
            ("compute.rst", COMPUTE_LIST_ENTRIES),
        ):
            if update_index_file(doc_src / fname, entries, remove=False):
                print(f"  registered OCTP entries in doc/src/{fname}")

    toc_script = lammps_root / "doc" / "utils" / "make-globbed-tocs.py"
    if toc_script.exists():
        subprocess.run(
            [sys.executable, str(toc_script), "-d", str(doc_src)],
            check=True,
            stdout=subprocess.DEVNULL,
        )
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("lammps_root", nargs="?", help="Path to the top-level LAMMPS directory")
    parser.add_argument("--remove", action="store_true", help="Remove synced OCTP docs from LAMMPS")
    args = parser.parse_args()

    octp_doc_dir = Path(__file__).resolve().parent
    lammps_root = (
        Path(args.lammps_root).resolve()
        if args.lammps_root
        else octp_doc_dir.parent.parent.parent
    )
    return sync_docs(lammps_root, octp_doc_dir, remove=args.remove)


if __name__ == "__main__":
    sys.exit(main())
