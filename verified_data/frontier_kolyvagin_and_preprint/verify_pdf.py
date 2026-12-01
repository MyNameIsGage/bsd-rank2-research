"""Render the manuscript with Poppler, test every page and write a digest-bound receipt."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import tempfile
from PIL import Image, ImageChops, ImageDraw
from pypdf import PdfReader

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
PDF = ROOT/"paper/rank2_bsd_389a1.pdf"
BUILD = HERE.parent/"paper_build"
ap = argparse.ArgumentParser(description=__doc__)
ap.add_argument("--preview-dir", type=Path, help="save contact sheets for visual review")
args = ap.parse_args()
receipts = []
reader = PdfReader(PDF)
with tempfile.TemporaryDirectory(prefix="rank2-render-", dir=ROOT) as tmp:
    directory = Path(tmp)
    subprocess.run(["pdftoppm", "-r", "72", "-gray", "-png", str(PDF), str(directory/"page")], check=True)
    sheets = []
    for i, path in enumerate(sorted(directory.glob("page-*.png"),key=lambda p:int(p.stem.split("-")[-1])),1):
        page = Image.open(path).convert("L")
        ink = ImageChops.invert(page).point(lambda x:255 if x>48 else 0).getbbox()
        txt = reader.pages[i-1].extract_text()
        assert "??" not in txt and len(txt.strip())>60 and ink
        assert ink[0]>20 and ink[1]>20 and ink[2]<page.width-20 and ink[3]<page.height-20
        receipts.append(dict(page=i, pixels=list(page.size), ink_bbox=list(ink), characters_extracted=len(txt.strip())))
        if args.preview_dir:
            if (i-1)%6==0:
                sheets.append(Image.new("RGB",(3*310,2*425),"#dedede"))
            x=310*((i-1)%3); y=425*(((i-1)%6)//3)
            page.thumbnail((300,390))
            sheets[-1].paste(page,(x+5,y+2))
            ImageDraw.Draw(sheets[-1]).text((x+8,y+396),str(i),fill="black")
    if args.preview_dir:
        args.preview_dir.mkdir(parents=True,exist_ok=True)
        for i, sheet in enumerate(sheets,1):
            sheet.save(args.preview_dir/f"pages-{i}.jpg",quality=88)
receipt = json.loads((BUILD/"build.json").read_text())
digest=hashlib.sha256(PDF.read_bytes()).hexdigest()
assert digest==receipt["pdf_sha256"] and len(receipts)==receipt["pages_by_pdfinfo"]
result=dict(pdf_sha256=digest,pages=len(receipts),render_dpi=72,
            checks="Poppler rendered and pypdf extracted every page. Text present, no unresolved ??, ink inside margins.",
            page_checks=receipts)
(BUILD/"pdf_check.json").write_text(json.dumps(result, indent=2)+"\n",encoding="utf-8",newline="\n")
print(f"All {len(receipts)} PDF pages rendered and passed text and margin checks.")
