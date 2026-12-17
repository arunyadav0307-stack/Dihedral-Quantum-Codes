from fontTools.ttLib import TTFont
f = TTFont("/tmp/YGQVLQ+LMMathExtension10-Regular.otf") if __import__("os").path.exists("/tmp/YGQVLQ+LMMathExtension10-Regular.otf") else None
import glob
paths = glob.glob("/tmp/*LMMathExtension*")
print("paths:", paths)
f = TTFont(paths[0])
cff = f["CFF "].cff
top = cff[cff.fontNames[0]]
enc = top.Encoding
if isinstance(enc, str):
    print("encoding name:", enc)
else:
    for code in (0x16, 0x17):
        try:
            print(f"code 0x{code:04X} -> {enc[code]}")
        except Exception as e:
            print(code, e)
# also list all glyph names with floor/ceil
names = set()
for gi, gname in enumerate(top.charset):
    names.add(gname)
print([n for n in sorted(names) if any(k in n.lower() for k in ("floor","ceil","big"))])
# If encoding gives names, print neighbors
if not isinstance(enc, str):
    for code in range(0x10, 0x1C):
        try: print(f"0x{code:04X} -> {enc[code]}")
        except: pass
