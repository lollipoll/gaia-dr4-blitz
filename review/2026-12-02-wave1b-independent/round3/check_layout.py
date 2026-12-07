"""Rebuild from the ZIP, compare rendered pages, and retain sheets for visual inspection."""
import json
import re
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile

from PIL import Image

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
PACKET = ROOT / "outreach/WAVE1B_COMPACT_REMNANTS_20261202"


def sheet(images, dest, width, columns):
    thumbs = []
    for image in images:
        with Image.open(image) as src:
            thumb = src.convert("RGB")
            thumb.thumbnail((width, 1650), Image.Resampling.LANCZOS)
            thumbs.append(thumb)
    height = max(i.height for i in thumbs)
    rows = (len(thumbs) + columns - 1) // columns
    out = Image.new("RGB", (columns*width, rows*height), "white")
    for i, thumb in enumerate(thumbs):
        out.paste(thumb, ((i % columns)*width, (i // columns)*height))
    out.save(dest, quality=87)


def run():
    with TemporaryDirectory(dir=ROOT, prefix=".wave1b-layout-") as temp, ZipFile(PACKET / "reproducibility_bundle.zip") as z:
        work = Path(temp)
        for name in ("paper.tex", "main_figure.png", "fig2_wd_sed_and_dilution.png", "fig3_adversarial_audit.png"):
            z.extract(name, work)
        for _ in range(2):
            subprocess.run(["pdflatex", "-halt-on-error", "-no-shell-escape", "-interaction=batchmode", "paper.tex"],
                           cwd=work, check=True, stdout=subprocess.DEVNULL)
        log = (work / "paper.log").read_text()
        matches = re.findall(r"(?mi)^.*(?:Overfull \\[hv]box|undefined (?:references|citations)|(?:Reference|Citation).*undefined).*$",log)
        for name, pdf in (("rebuilt", work / "paper.pdf"), ("delivered", PACKET / "paper.pdf")):
            subprocess.run(["mutool", "draw", "-q", "-r", "110", "-o", str(work/f"{name}-%d.png"), str(pdf)],check=True)
        pages = sorted(work.glob("delivered-*.png"))
        equal = []
        for page in pages:
            with Image.open(page) as a, Image.open(work/page.name.replace("delivered","rebuilt")) as b:
                equal.append(a.size == b.size and a.tobytes() == b.tobytes())
        assert len(pages) == 7 and all(equal) and not matches
        for i in range(0, 7, 2):
            chunk = pages[i:i+2]
            sheet(chunk, HERE / f"pages_{i+1}_{i+len(chunk)}.jpg", 750, len(chunk))
        sheet([PACKET/"main_figure.png", PACKET/"social_hero_card.png"], HERE/"fields_hero.jpg", 880, 2)
        sheet([PACKET/"fig2_wd_sed_and_dilution.png", PACKET/"fig3_adversarial_audit.png"], HERE/"diagnostics.jpg", 1150, 1)
        return dict(pdflatex_passes=2, pages=len(pages), render_dpi=110, pixels_match=equal, final_log_warnings_checked=matches)


if __name__ == "__main__":
    (HERE/"layout_checks.json").write_text(json.dumps(run(),indent=2)+"\n")
