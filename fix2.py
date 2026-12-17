src=open('check_q8.py').read()
src=src.replace("return 's' if e==0 else 'sr'+str(e)","return 's' if e==0 else ('sr' if e==1 else 'sr'+str(e))")
open('check_q8.py','w').write(src)
