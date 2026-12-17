import pymupdf, io
doc = pymupdf.open("Di heral.pdf")
# find font xref for LMMathExtension10 on page 12 (index 11)
page = doc[11]
fonts = page.get_fonts(full=True)
target = None
for f in fonts:
    if "LMMathExtension10" in f[3]:
        target = f
        print("found:", f)
if target:
    xref = target[0]
    name, ext, typ, buf = doc.extract_font(xref)
    print("extracted:", name, ext, typ, len(buf))
    open(f"/tmp/{name}.{ext}", "wb").write(buf)
    try:
        from fontTools.ttLib import TTFont
        f = TTFont(f"/tmp/{name}.{ext}")
        cmap = f.getBestCmap()
        for code in (0x16, 0x17):
            gname = cmap.get(code)
            print(f"U+{code:04X} -> {gname}")
            if gname and "glyf" in f:
                pass
        # also print some known names to verify
        gn = f.getGlyphOrder()
        print("sample glyph names:", [n for n in gn if any(k in n for k in ("floor","ceil","paren","bracket"))][:20])
        # glyph-to-name via post table for slots
        post = f["post"]
        # try glyphNames by index: get cmap through glyf order
        for code in (0x16, 0x17):
            gname = cmap.get(code)
            if gname:
                print(f"U+{code:04X} -> {gname}")
    except ImportError:
        print("fontTools not installed")
