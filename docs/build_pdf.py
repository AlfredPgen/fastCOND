"""Build docs/fastCOND_vs_GCTA.pdf from docs/fastCOND_vs_GCTA.md: pandoc (through pypandoc) to .docx with a compact
reference style (native Word equations), then Word to PDF (Windows, Word installed). The .docx stays local.
    python -P docs/build_pdf.py
"""
import os
import subprocess
import tempfile

import pypandoc
from docx import Document
from docx.shared import Cm, Pt

here = os.path.dirname(os.path.abspath(__file__))
stem = os.path.join(here, "fastCOND_vs_GCTA")
md, docx, pdf = stem + ".md", stem + ".docx", stem + ".pdf"

ref = os.path.join(tempfile.mkdtemp(), "reference.docx")
with open(ref, "wb") as f:
    f.write(subprocess.run([pypandoc.get_pandoc_path(), "--print-default-data-file", "reference.docx"],
                           check=True, capture_output=True).stdout)
d = Document(ref)
for s in d.sections:
    s.left_margin = s.right_margin = Cm(2.1)
    s.top_margin = s.bottom_margin = Cm(1.9)
SIZES = {"Normal": 10.5, "Body Text": 10.5, "First Paragraph": 10.5, "Compact": 10.5, "Title": 17, "Subtitle": 11.5,
         "Date": 10, "Heading 1": 13.5, "Heading 2": 12, "Table Caption": 9.5, "Caption": 9.5, "Block Text": 10.5}
for st in d.styles:
    if st.name in SIZES and st.font is not None:
        st.font.size = Pt(SIZES[st.name])
        st.font.name = "Calibri"
    if st.name in ("Body Text", "First Paragraph", "Compact") and getattr(st, "paragraph_format", None) is not None:
        st.paragraph_format.space_before = Pt(3)
        st.paragraph_format.space_after = Pt(4)
    if st.name == "Heading 1" and getattr(st, "paragraph_format", None) is not None:
        st.paragraph_format.space_before = Pt(10)
        st.paragraph_format.space_after = Pt(3)
d.save(ref)

pypandoc.convert_file(md, "docx", outputfile=docx, extra_args=["--resource-path", here, "--reference-doc", ref])

# tables: left-aligned, full width, 9.5 pt, never split across pages; then export to PDF
ps = f"""
$w = New-Object -ComObject Word.Application
$w.Visible = $false
try {{
  $d = $w.Documents.Open('{docx}')
  $d.Repaginate()
  $tw = $d.PageSetup.PageWidth - $d.PageSetup.LeftMargin - $d.PageSetup.RightMargin
  foreach ($t in $d.Tables) {{
    $sum = 0
    foreach ($c in $t.Columns) {{ $sum += $c.Width }}
    foreach ($c in $t.Columns) {{ $c.Width = $c.Width * $tw / $sum }}
    $t.Rows.Alignment = 0
    $t.Range.ParagraphFormat.Alignment = 0
    $t.Range.Font.Size = 9.5
    $t.Range.ParagraphFormat.SpaceBefore = 1
    $t.Range.ParagraphFormat.SpaceAfter = 1
    $t.Rows.AllowBreakAcrossPages = 0
    $n = $t.Rows.Count
    for ($i = 1; $i -lt $n; $i++) {{ $t.Rows.Item($i).Range.ParagraphFormat.KeepWithNext = -1 }}
  }}
  $d.Save()
  $d.SaveAs([ref]'{pdf}', [ref]17)
  $d.Close()
}} finally {{ $w.Quit() }}
"""
subprocess.run(["powershell", "-NoProfile", "-Command", ps], check=True)
print("Wrote", pdf)
