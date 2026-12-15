from pathlib import Path
import hashlib

HERE=Path(__file__).resolve().parent

def check():
    for line in (HERE/'FROZEN.sha256').read_text().splitlines():
        digest,name=line.split('  ')
        if hashlib.sha256((HERE/name).read_bytes()).hexdigest()!=digest:
            raise ValueError('Frozen file changed: '+name)

if __name__=='__main__':check()
