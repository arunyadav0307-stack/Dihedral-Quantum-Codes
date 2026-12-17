import pymupdf
doc = pymupdf.open("Di heral.pdf")
page = doc[11]
# tight crop around just the delimiters of the bound (from earlier layout: fraction around x 180-330, y 205-235)
clip = pymupdf.Rect(175, 200, 345, 240)
pix = page.get_pixmap(clip=clip, dpi=900)
pix.save("bound_zoom.png")
print("saved", pix.width, pix.height)
