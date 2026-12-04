import sys
def edit(f, pairs):
    raw=open(f,'rb').read(); crlf=b'\r\n' in raw
    s=raw.decode().replace('\r\n','\n')
    for a,b in pairs:
        assert s.count(a)==1,(f,a[:60]); s=s.replace(a,b,1)
    if crlf: s=s.replace('\n','\r\n')
    open(f,'wb').write(s.encode())
