import csv, hashlib, urllib.request
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
p=Path(__file__).parent;d=p/'data';d.mkdir(exist_ok=True)
def get(r):
 f=d/r['filename']
 def valid(x):return x.exists() and x.stat().st_size==int(r['bytes']) and hashlib.sha256(x.read_bytes()).hexdigest()==r['sha256']
 if not valid(f):
  tmp=f.with_suffix(f.suffix+'.part')
  with urllib.request.urlopen(r['url'],timeout=120) as response,tmp.open('wb') as out:
   while chunk:=response.read(1024*1024):out.write(chunk)
  if not valid(tmp):tmp.unlink();raise ValueError(f'Source changed: {f.name}')
  tmp.replace(f)
 print('verified',f.name)
with open(p/'results/input_manifest.csv') as f: rows=list(csv.DictReader(f))
with ThreadPoolExecutor(max_workers=5) as e:list(e.map(get,rows))
