"""Immutable, source-bound cross-input objects; no completed-body conclusions."""
import contextlib,fcntl,hashlib,json,os,platform,shlex,shutil,subprocess,time,uuid
from pathlib import Path
ROOT=Path(__file__).resolve().parent

def root():return Path(os.environ.get('SRP_SHARED_CACHE',ROOT/'shared-cache')).resolve()
def canonical(x):return json.loads(json.dumps(x))
def digest(x):return hashlib.sha256(json.dumps(canonical(x),sort_keys=True,separators=(',',':')).encode()).hexdigest()
def atomic(path,data):
 path.parent.mkdir(parents=True,exist_ok=True);tmp=path.with_name('.'+path.name+'.'+uuid.uuid4().hex)
 with tmp.open('wb') as f:f.write(data);f.flush();os.fsync(f.fileno())
 os.replace(tmp,path)
def write(path,x):atomic(path,(json.dumps(x,sort_keys=True)+'\n').encode())
@contextlib.contextmanager
def locked(kind,key):
 folder=root()/kind;folder.mkdir(parents=True,exist_ok=True)
 with (folder/(key+'.lock')).open('a+') as f:
  fcntl.flock(f,fcntl.LOCK_EX);yield folder

def event(kind,key,hit,start,**extra):
 row=dict(kind=kind,key=key,hit=hit,seconds=time.monotonic()-start,**extra)
 run=os.environ.get('SRP_RUN_DIRECTORY')
 if run:
  with (Path(run)/'cache-events.jsonl').open('a') as f:f.write(json.dumps(row)+'\n')
 return row

def kernel(source,include,out,source_key):
 """Discover actual non-system headers; bind toolchain, flags and source bytes."""
 start=time.monotonic();compiler=str(Path(shutil.which('c++')).resolve())
 flags=['-O3','-std=c++17','-fPIC','-shared','-fno-fast-math','-ffp-contract=off','-I'+str(include)]
 deps=subprocess.run([compiler,'-std=c++17','-MM','-I'+str(include),str(source)],check=True,capture_output=True,text=True).stdout
 paths=sorted({Path(s).resolve() for s in shlex.split(deps.replace('\\\n',' ').split(':',1)[1])})
 identity=dict(format='native-kernel-1',compiler=compiler,compiler_version=subprocess.check_output([compiler,'--version'],text=True),platform=platform.platform(),machine=platform.machine(),flags=flags,
  dependencies={str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in paths})
 key=digest(identity);suffix='.dylib' if platform.system()=='Darwin' else '.so'
 with locked('kernels',key) as folder:
  binary=folder/(key+suffix);receipt=folder/(key+'.json');hit=False
  if binary.exists() and receipt.exists():
   try:
    record=json.loads(receipt.read_text());hit=record['identity']==identity and record['binary_sha256']==hashlib.sha256(binary.read_bytes()).hexdigest()
   except (ValueError,KeyError):pass
  if not hit:
   tmp=folder/('.build-'+uuid.uuid4().hex+suffix)
   try:subprocess.run([compiler,*flags,str(source),'-o',str(tmp)],check=True);os.replace(tmp,binary)
   finally:
    if tmp.exists():tmp.unlink()
   record=dict(identity=identity,binary_sha256=hashlib.sha256(binary.read_bytes()).hexdigest());write(receipt,record)
  out.mkdir(parents=True,exist_ok=True);dest=out/('disk-'+source_key[:16]+suffix)
  if not dest.exists() or hashlib.sha256(dest.read_bytes()).hexdigest()!=record['binary_sha256']:
   atomic(dest,binary.read_bytes())
  write(out/'cache-receipt.json',dict(key=key,**record))
 event('kernel',key,hit,start)
 return dest

def region_dependencies(faces,chart):
 """Record every geometric input read by rigid_region.seeds, not the suffix."""
 known=set(faces[chart['base_face']]);operations=[]
 for step in chart['steps']:
  kind=step['kind']
  if kind=='panel':
   child=faces[step['child']];operations.append(dict(kind=kind,face=child,anchors=step['anchors']));known.update(child)
  elif kind=='hinge':
   parent,child=faces[step['parent']],faces[step['child']];v=step['vertex'];incident=[i for i,f in enumerate(faces) if v in f]
   if len(incident)!=3 or not {step['parent'],step['child']}<=set(incident):raise ValueError('No complete trivalent hinge star')
   other,=set(incident)-{step['parent'],step['child']}
   operations.append(dict(kind=kind,parent=parent,child=child,edge=step['edge'],vertex=v,third_face_size=len(faces[other]),component=step['component']))
   known.update(child)
  elif kind=='sphere':
   operations.append(dict(kind=kind,vertex=step['vertex'],anchors=step['anchors'],sphere=step['sphere']));known.add(step['vertex'])
  else:raise ValueError('Unsupported cached operation')
 if sorted(known)!=chart['known']:raise ValueError('Incorrect region support')
 chords=set()
 for face in faces:
  pairs=[(i,v) for i,v in enumerate(face) if v in known]
  for a,(i,v) in enumerate(pairs):
   for j,w in pairs[a+1:]:
    k=min(abs(j-i),len(face)-abs(j-i));token=(1,1) if k==1 else (len(face),k)
    chords.add((min(v,w),max(v,w),*token))
 return dict(base=faces[chart['base_face']],operations=operations,known=sorted(known),hinge_signs=chart['hinge_signs'],sphere_signs=chart['sphere_signs'],chords=[list(x) for x in sorted(chords)])

def validate_region(payload,chart):
 from itertools import product
 decisions=payload['decisions'];words=[[1,*bits] for bits in product((-1,1),repeat=chart['hinge_signs']+chart['sphere_signs']-1)]
 if [r['word'] for r in decisions]!=words:raise ValueError('Incomplete cached sign cover')
 seen=set()
 for r in decisions:
  if r['status']=='seed':
   if r['seed']!=len(seen):raise ValueError('Invalid seed index')
   seen.add(r['seed'])
  elif r['status']=='duplicate':
   if r['seed'] not in seen:raise ValueError('Unknown duplicate')
  elif r['status'] not in ('excluded','open'):raise ValueError('Unknown seed status')
 if len(seen)!=len(payload['seeds']) or len(payload['boxes'])!=len(seen):raise ValueError('Incomplete seed bank')
 for pts,box in zip(payload['seeds'],payload['boxes']):
  if sorted(map(int,pts))!=chart['known']:raise ValueError('Wrong seed support')
  if box is not None:
   if box['scale']!=1<<40 or sorted(map(int,box['bounds']))!=chart['known']:raise ValueError('Wrong enclosure support')
   for v in box['bounds'].values():
    if len(v)!=3 or any(len(b)!=2 or any(type(x)is not int for x in b) or b[0]>b[1] for b in v):raise ValueError('Invalid enclosure')

def region(faces,chart,producer):
 from reference import software_identity
 import flint
 start=time.monotonic();identity=dict(format='exact-rigid-region-1',dependencies=region_dependencies(faces,chart),software=software_identity(),flint=flint.__version__)
 identity=canonical(identity)
 key=digest(identity)
 with locked('regions',key) as folder:
  path=folder/(key+'.json');hit=False;payload=None
  if path.exists():
   try:
    record=json.loads(path.read_text());payload=record['payload']
    if record['identity']!=identity or record['sha256']!=digest(payload):raise ValueError('Changed cache')
    validate_region(payload,chart);hit=True
   except (ValueError,KeyError,TypeError):payload=None
  if not hit:
   payload=canonical(producer());validate_region(payload,chart);write(path,dict(identity=identity,payload=payload,sha256=digest(payload)))
 receipt=event('region',key,hit,start,seed_count=len(payload['seeds']))
 return payload,dict(receipt,identity=identity,payload_sha256=digest(payload))
