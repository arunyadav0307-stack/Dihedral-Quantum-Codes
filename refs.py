import pymupdf
doc = pymupdf.open("Di heral.pdf")
# references are at the end (pages 15-19)
for pno in range(14, doc.page_count):
    t = doc[pno].get_text()
    if "References" in t or "[1]" in t:
        print(f"===== PAGE {pno+1} =====")
        print(t)
