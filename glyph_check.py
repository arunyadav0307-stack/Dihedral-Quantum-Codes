import pymupdf
doc = pymupdf.open("Di heral.pdf")
# Search all pages for the bound expression and dump raw unicode codepoints
for pno in range(doc.page_count):
    page = doc[pno]
    d = page.get_text("rawdict")
    chars = []
    for b in d["blocks"]:
        if b["type"] != 0: continue
        for l in b["lines"]:
            for s in l["spans"]:
                for c in s["chars"]:
                    chars.append(c["c"])
    full = "".join(chars)
    # locate occurrences of "GAB" preceded by | and d0-ish
    import re
    for m in re.finditer(r".{12}[dD]0.{0,4}\|GAB\|.{6}", full):
        seg = m.group(0)
        print(f"PAGE {pno+1}: {seg!r}")
        print("  codepoints:", " ".join(f"U+{ord(ch):04X}({ch!r})" for ch in seg))
