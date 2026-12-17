import pymupdf
doc = pymupdf.open("Di heral.pdf")
page = doc[11]
clip = pymupdf.Rect(100, 196, 400, 250)
pix = page.get_pixmap(clip=clip, dpi=400)
pix.save("theorem_bound.png")
print("saved", pix.width, pix.height)
