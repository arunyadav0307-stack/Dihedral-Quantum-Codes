import re
src=open('check_q8.py').read()
old="""def d8_parse(x):
    if x=='1': return (0,0)
    if 's' not in x:
        k=1 if x=='r' else int(x[1:]); return (k%4,0)
    rest=x[1:]
    if rest=='': return (0,1)
    return (int(rest)%4,1)"""
new="""def d8_parse(x):
    if x=='1': return (0,0)
    if 's' not in x:
        if x=='r': return (1,0)
        return (int(x[1:])%4,0)
    rest=x[1:]
    if rest=='': return (0,1)
    if rest=='r': return (1,1)
    if rest.startswith('r'): rest=rest[1:]
    return (int(rest)%4,1)"""
assert old in src
src=src.replace(old,new)
open('check_q8.py','w').write(src)
