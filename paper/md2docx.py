"""Markdown to the Word file a journal takes: double spacing, continuous line numbers, page numbers.

pandoc writes the document. This then edits the package pandoc wrote, because the three things a
submission system checks for are not things pandoc has options for: line numbering and a page footer are
section properties, and the body face and line spacing are document defaults. Editing the output rather
than supplying a reference document keeps the whole format in this one file, where it can be read.

Used by ``paper/export.py``; run directly it converts one file:

    uv run python paper/md2docx.py manuscript.md manuscript.docx [--single] [--no-line-numbers] [--landscape]
"""

from __future__ import annotations

import re
import subprocess
import sys
import zipfile
from pathlib import Path

W = "http://schemas.openxmlformats.org/wordprocessingml/2006/main"
R = "http://schemas.openxmlformats.org/officeDocument/2006/relationships"

FOOTER = (
    '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
    f'<w:ftr xmlns:w="{W}" xmlns:r="{R}">'
    # the footer is kept out of the line count: Word never numbers it, LibreOffice does unless told not to
    '<w:p><w:pPr><w:suppressLineNumbers/><w:jc w:val="center"/></w:pPr>'
    '<w:r><w:fldChar w:fldCharType="begin"/></w:r>'
    '<w:r><w:instrText xml:space="preserve"> PAGE </w:instrText></w:r>'
    '<w:r><w:fldChar w:fldCharType="separate"/></w:r>'
    "<w:r><w:t>1</w:t></w:r>"
    '<w:r><w:fldChar w:fldCharType="end"/></w:r>'
    "</w:p></w:ftr>"
)


def convert(
    source: Path,
    target: Path,
    line_numbers: bool = True,
    double_spaced: bool = True,
    landscape: bool = False,
) -> None:
    raw = target.with_suffix(".raw.docx")
    subprocess.run(
        ["pandoc", str(source), "-f", "markdown+superscript+subscript+pipe_tables", "-o", str(raw)],
        check=True,
    )
    with zipfile.ZipFile(raw) as package:
        parts = {name: package.read(name) for name in package.namelist()}
    raw.unlink()

    # --- body font and double spacing, set as document defaults so every style inherits them
    styles = parts["word/styles.xml"].decode()
    defaults = (
        "<w:docDefaults><w:rPrDefault><w:rPr>"
        '<w:rFonts w:ascii="Times New Roman" w:hAnsi="Times New Roman" w:eastAsia="Times New Roman"'
        ' w:cs="Times New Roman"/><w:sz w:val="24"/><w:szCs w:val="24"/>'
        '<w:lang w:val="en-GB" w:eastAsia="en-GB" w:bidi="ar-SA"/>'
        "</w:rPr></w:rPrDefault><w:pPrDefault><w:pPr>"
        f'<w:spacing w:line="{480 if double_spaced else 276}" w:lineRule="auto"/>'
        "</w:pPr></w:pPrDefault></w:docDefaults>"
    )
    styles, n = re.subn(r"<w:docDefaults>.*?</w:docDefaults>", defaults, styles, count=1, flags=re.S)
    if n != 1:
        raise SystemExit("could not find the document defaults to replace")
    # pandoc's headings are a blue theme face; a manuscript wants them in the body face, in black
    styles = re.sub(
        r"<w:rFonts [^>]*Theme=[^>]*/>",
        '<w:rFonts w:ascii="Times New Roman" w:hAnsi="Times New Roman" w:eastAsia="Times New Roman"'
        ' w:cs="Times New Roman"/>',
        styles,
    )
    styles = re.sub(r"<w:color [^>]*themeColor[^>]*/>", '<w:color w:val="000000"/>', styles)
    if landscape:
        # a table document: cells are set in pandoc's Compact style, which is given a smaller face so
        # that eight columns fit a page without breaking a header inside a word
        styles, n = re.subn(
            r'(<w:style [^>]*w:styleId="Compact".*?)(</w:style>)',
            r'\1<w:rPr><w:sz w:val="20"/><w:szCs w:val="20"/></w:rPr>\2',
            styles,
            count=1,
            flags=re.S,
        )
        if n != 1:
            raise SystemExit("could not find the table cell style")
    parts["word/styles.xml"] = styles.encode()

    # --- the footer part, its relationship and its content type
    parts["word/footer1.xml"] = FOOTER.encode()
    rels = parts["word/_rels/document.xml.rels"].decode()
    rid = "rIdFooter1"
    rels = rels.replace(
        "</Relationships>",
        f'<Relationship Type="{R}/footer" Id="{rid}" Target="footer1.xml"/></Relationships>',
    )
    parts["word/_rels/document.xml.rels"] = rels.encode()
    types = parts["[Content_Types].xml"].decode()
    types = types.replace(
        "</Types>",
        '<Override PartName="/word/footer1.xml" ContentType="application/vnd.openxmlformats-'
        'officedocument.wordprocessingml.footer+xml"/></Types>',
    )
    parts["[Content_Types].xml"] = types.encode()

    # --- section properties: the footer reference, the page geometry, then line numbering, which is
    # the order the schema asks for. Whatever pandoc wrote there is replaced, so the page is the same
    # whichever version of pandoc produced the file.
    document = parts["word/document.xml"].decode()
    sections = re.findall(r"<w:sectPr\b.*?</w:sectPr>|<w:sectPr\b[^>]*/>", document, flags=re.S)
    if not sections:
        document = document.replace("</w:body>", "<w:sectPr></w:sectPr></w:body>")
        sections = ["<w:sectPr></w:sectPr>"]
    size = (
        '<w:pgSz w:w="15840" w:h="12240" w:orient="landscape"/>'
        if landscape
        else '<w:pgSz w:w="12240" w:h="15840"/>'
    )
    margins = (
        '<w:pgMar w:top="1440" w:right="1440" w:bottom="1440" w:left="1440"'
        ' w:header="720" w:footer="720" w:gutter="0"/>'
    )
    numbering = '<w:lnNumType w:countBy="1" w:restart="continuous"/>' if line_numbers else ""
    rebuilt = (
        f'<w:sectPr><w:footerReference w:type="default" r:id="{rid}"/>{size}{margins}{numbering}</w:sectPr>'
    )
    head, _, tail = document.rpartition(sections[-1])
    document = head + rebuilt + tail
    if "xmlns:r=" not in document[:2000]:
        document = document.replace("<w:document ", f'<w:document xmlns:r="{R}" ', 1)
    parts["word/document.xml"] = document.encode()

    with zipfile.ZipFile(target, "w", zipfile.ZIP_DEFLATED) as package:
        # the content-types part must come first in the package
        package.writestr("[Content_Types].xml", parts.pop("[Content_Types].xml"))
        for name, data in parts.items():
            package.writestr(name, data)


if __name__ == "__main__":
    convert(
        Path(sys.argv[1]),
        Path(sys.argv[2]),
        line_numbers="--no-line-numbers" not in sys.argv,
        double_spaced="--single" not in sys.argv,
        landscape="--landscape" in sys.argv,
    )
    print("wrote", sys.argv[2])
