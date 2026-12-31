import re,hashlib,tarfile
from pathlib import Path
assert hashlib.sha256(Path('ott.tgz').read_bytes()).hexdigest()=='c447c83e49f0cf61fa96d9a02c6135b809abf315ad384fdb26b88359a28da12c'
s=tarfile.open('ott.tgz').extractfile('opentree16.1_tree/labelled_supertree/labelled_supertree_ottnames.tre').read().decode()
def paths(family):
    stop=s.index(')'+family+'_ott')
    depth=1
    j=stop
    while depth:
        j-=1
        depth+=(s[j]==')')-(s[j]=='(')
    stack=[]
    out={}
    for m in re.finditer(r'[()]|[^(),]+',s[j:stop]):
        token=m.group()
        if token=='(':stack.append(m.start())
        elif token==')':stack.pop()
        elif re.fullmatch('[A-Z][a-z-]+_[a-z-]+_ott[0-9]+',token):
            name=token.split('_ott')[0].replace('_',' ')
            out[name]=tuple(stack)
    return out
if __name__=='__main__':
 from select50 import sp
 for f in ['Apoidea','Syrphidae','Sphingidae']:
    p=paths(f)
    print(f,len(p),len(set(p)&set(sp.species)))
