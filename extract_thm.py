import pymupdf
doc = pymupdf.open("Di heral.pdf")
# Theorem 3.8 is on page 12 (0-indexed 11) per earlier extraction "PAGE 12"
for pno in [11, 12]:
    page = doc[pno]
    text = page.get_text()
    print(f"===== PAGE {pno+1} =====")
    # find the theorem region
    idx = text.find("Theorem 3.8")
    if idx == -1:
        idx = text.find("We need the following lemma")
    print(text[idx:idx+3500] if idx>=0 else text[:3500])
