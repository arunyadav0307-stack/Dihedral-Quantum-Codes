import pymupdf
doc = pymupdf.open("Di heral.pdf")
full_all = []
for pno in range(doc.page_count):
    d = doc[pno].get_text("rawdict")
    for b in d["blocks"]:
        if b["type"] != 0: continue
        for l in b["lines"]:
            for s in l["spans"]:
                for c in s["chars"]:
                    full_all.append((pno+1, c["c"], s["font"]))
print("=== occurrences of U+0016 / U+0017 with context ===")
for i,(p,ch,font) in enumerate(full_all):
    if ch in ("\x16","\x17"):
        ctx = "".join(c for _,c,_ in full_all[max(0,i-50):i+50])
        print(f"p{p} {ord(ch):04X} font={font}: ...{ctx}...")
print()
print("=== ceiling U+2308/2309 anywhere? ===")
found = [(p,ch) for p,ch,f in full_all if ch in ("⌈","⌉")]
print(found[:20] if found else "NONE")
print("=== floor U+230A/230B occurrences ===")
print([(p,ch) for p,ch,f in full_all if ch in ("⌊","⌋")])
