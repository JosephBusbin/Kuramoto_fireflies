"""Copy Manim's rendered output into figures/ under stable filenames.

Manim writes into `media/`, which this project treats as scratch space and does not
track. It also stamps still-frame filenames with its own version number, e.g.
`InfiniteKuramotoBifurcation_ManimCE_v0.22.1.png`, so linking to them directly from
the README would break on the next Manim upgrade.

This script copies the final renders to `figures/` with fixed, descriptive names so
documentation links stay valid, and so the figures the project ships are versioned
alongside the code that produced them.

Usage:

    python make_figures.py          # copy whatever has been rendered
    python make_figures.py --check  # report what is missing, copy nothing
"""

from __future__ import annotations

import argparse
import shutil
import sys
from pathlib import Path

ROOT = Path(__file__).parent
MEDIA = ROOT / "media"
FIGURES = ROOT / "figures"

# (script stem, scene name, destination stem)
SCENES = [
    ("kuramoto_ord_par_sim", "InfiniteKuramotoOrderParameter", "01_order_parameter_sync"),
    (
        "kuramoto_ord_par_sim",
        "InfiniteKuramotoOrderParameterIncoherence",
        "02_order_parameter_decay",
    ),
    ("kuramoto_3d_sync", "Kuramoto3DSynchronization", "03_ensemble_3d"),
    ("kuramoto_k_bifur_sim", "InfiniteKuramotoBifurcation", "04_pitchfork_bifurcation"),
    ("kuramoto_led_firesync_bifur", "LedFiresyncBifurcation", "05_prc_bifurcation"),
    ("kuramoto_led_firesync_bifur", "PRCShapeComparison", "06_prc_shape_comparison"),
]

QUALITY_DIRS = ("1080p60", "720p30", "480p15")


def find_video(script: str, scene: str) -> Path | None:
    """Highest-quality rendered mp4 for a scene, if one exists."""
    for quality in QUALITY_DIRS:
        candidate = MEDIA / "videos" / script / quality / f"{scene}.mp4"
        if candidate.is_file():
            return candidate
    return None


def find_image(script: str, scene: str) -> Path | None:
    """Still frame for a scene, ignoring Manim's version stamp in the filename.

    The glob is anchored on Manim's `_ManimCE_v` stamp rather than a bare `{scene}*`
    prefix. A bare prefix is ambiguous: `InfiniteKuramotoOrderParameter*` also matches
    `InfiniteKuramotoOrderParameterIncoherence_...png`, which silently pairs one
    scene's figure with another scene's name.
    """
    image_dir = MEDIA / "images" / script
    if not image_dir.is_dir():
        return None
    exact = image_dir / f"{scene}.png"
    if exact.is_file():
        return exact
    matches = sorted(image_dir.glob(f"{scene}_ManimCE_v*.png"))
    return matches[-1] if matches else None


def is_stale(source: Path, script: str) -> bool:
    """True if the render predates the script that produced it.

    Worth checking rather than copying blindly: this project's PRC scenes changed
    model and changed what the K axis means, so an older render of the same scene
    name is not merely out of date, it is wrong.
    """
    script_path = ROOT / f"{script}.py"
    if not script_path.is_file():
        return False
    return source.stat().st_mtime < script_path.stat().st_mtime


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--check",
        action="store_true",
        help="report what is missing without copying anything",
    )
    args = parser.parse_args(argv)

    if not args.check:
        FIGURES.mkdir(exist_ok=True)

    copied = 0
    missing: list[str] = []
    stale: list[str] = []

    for script, scene, dest_stem in SCENES:
        for finder, suffix in ((find_video, ".mp4"), (find_image, ".png")):
            source = finder(script, scene)
            target = FIGURES / f"{dest_stem}{suffix}"
            if source is None:
                missing.append(f"{scene}{suffix}")
                continue
            if is_stale(source, script):
                stale.append(f"{scene}{suffix}")
                continue
            if args.check:
                print(f"  would copy {source.relative_to(ROOT)} -> {target.name}")
                continue
            shutil.copy2(source, target)
            size_kb = target.stat().st_size / 1024
            print(f"  {target.name:<36} {size_kb:>8.0f} KiB")
            copied += 1

    if stale:
        print("\n  STALE -- render predates the script, skipped:")
        for name in stale:
            print(f"    {name}")
        print("  these would not match the current code; re-render them.")

    if missing:
        print("\n  not yet rendered:")
        for name in missing:
            print(f"    {name}")

    if stale or missing:
        print("\n  render with `manim -qh <script> <Scene>` (mp4) and "
              "`manim -sqh <script> <Scene>` (png); see README.md.")

    if not args.check:
        total = sum(p.stat().st_size for p in FIGURES.glob("*")) / 1024 / 1024 if FIGURES.is_dir() else 0.0
        print(f"\n  {copied} file(s) copied, figures/ now {total:.1f} MiB")

    return 0


if __name__ == "__main__":
    sys.exit(main())
