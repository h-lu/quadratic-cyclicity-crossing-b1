"""Check the final TeX log and basic PDF properties with Poppler."""
import re
from pathlib import Path
from subprocess import check_output
from xml.etree import ElementTree

pdf = Path("build/crossing.pdf")
log = pdf.with_suffix(".log").read_text(errors="replace")
issues = re.findall(
    r"^.*(?:Warning:|Overfull |Underfull |Missing character:|Error:|^!).*$",
    log, re.MULTILINE,
)
if issues:
    raise SystemExit("\n".join(issues))
if "Output written on" not in log:
    raise SystemExit("Incomplete TeX log")


def poppler(*args):
    return check_output(args, text=True, encoding="utf-8")


fonts = poppler("pdffonts", pdf).splitlines()[2:]
if not fonts or any(row.split()[-5] != "yes" or "Type 3" in row for row in fonts):
    raise SystemExit("Missing fonts or a bitmap font in the PDF")
if poppler("pdfimages", "-list", pdf).splitlines()[2:]:
    raise SystemExit("Unexpected raster content in the vector manuscript")

bbox = ElementTree.fromstring(poppler("pdftotext", "-bbox", pdf, "-"))
pages = bbox.findall(".//{*}page")
if not pages:
    raise SystemExit("Could not find the PDF pages")
for i, page in enumerate(pages, 1):
    for side, mm in [("width", 210), ("height", 297)]:
        if abs(float(page.get(side)) - mm*72/25.4) > 0.1:
            raise SystemExit(f"Expected portrait A4 on page {i}")
    words = page.findall("{*}word")
    if not words:
        raise SystemExit(f"Empty page {i}")
    for word in words:
        if "??" in word.text or "\ufffd" in word.text:
            raise SystemExit(f"Unresolved reference or glyph on page {i}")
        for axis, size in [("x", "width"), ("y", "height")]:
            lo = float(word.get(axis+"Min"))
            hi = float(word.get(axis+"Max"))
            if not 0 <= lo <= hi <= float(page.get(size)):
                raise SystemExit(f"Clipped text on page {i}: {word.text}")

print(f"PDF: {len(pages)} A4 pages, {len(fonts)} embedded fonts, vector graphics.")
print("No TeX warnings or boxes outside the page. Layout also needs visual inspection.")
