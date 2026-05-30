"""
Export phase_diffusion_notes.md to PDF via pandoc + xelatex.

The memo uses ```math fenced blocks (not native pandoc). This script converts them
to $$ ... $$ display math before calling pandoc.
"""

from __future__ import annotations

import re
import subprocess
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
MD_SRC = REPO_ROOT / "phase_diffusion_notes.md"
MD_TMP = REPO_ROOT / ".phase_diffusion_notes_pandoc.md"
PDF_OUT = REPO_ROOT / "phase_diffusion_notes.pdf"


def math_fences_to_display(text: str) -> str:
    """```math ... ``` -> $$ ... $$"""
    pattern = re.compile(r"```math\s*\n(.*?)```", re.DOTALL)

    def repl(match: re.Match[str]) -> str:
        body = match.group(1).strip("\n")
        return f"$$\n{body}\n$$"

    return pattern.sub(repl, text)


def html_img_to_markdown(text: str) -> str:
    """<img src=... alt=... width=... /> -> ![alt](src){width=...} for pandoc PDF."""
    pattern = re.compile(
        r'<img\s+src="([^"]+)"\s+alt="([^"]*)"\s+width="([^"]+)"\s*/>',
        re.MULTILINE,
    )

    def repl(match: re.Match[str]) -> str:
        src, alt, width = match.group(1), match.group(2), match.group(3)
        return f"![{alt}]({src}){{width={width.strip()}}}"

    return pattern.sub(repl, text)


def main() -> None:
    if not MD_SRC.is_file():
        raise SystemExit(f"Missing {MD_SRC}")

    raw = MD_SRC.read_text(encoding="utf-8")
    converted = math_fences_to_display(raw)
    converted = html_img_to_markdown(converted)
    MD_TMP.write_text(converted, encoding="utf-8")

    cmd = [
        "pandoc",
        str(MD_TMP),
        "-o",
        str(PDF_OUT),
        "--pdf-engine=xelatex",
        "-V",
        "CJKmainfont=Hiragino Mincho ProN",
        "-V",
        "CJKmonofont=Hiragino Sans",
        "-V",
        "geometry:margin=2.5cm",
        "--resource-path",
        f"{REPO_ROOT}:{REPO_ROOT / 'fig'}",
        "-f",
        "markdown+tex_math_dollars+implicit_figures",
        "--standalone",
    ]
    print("Running:", " ".join(cmd))
    subprocess.run(cmd, check=True, cwd=REPO_ROOT)
    print(f"Wrote {PDF_OUT}")


if __name__ == "__main__":
    main()
