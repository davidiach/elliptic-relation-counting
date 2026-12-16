"""Cross-check the ec-dlog-lean-v1 source ZIP against Git and the module inventory."""
import argparse
import hashlib
import re
import subprocess
import zipfile
from pathlib import Path

COMMIT = 'da1a0f64cfafdffb6dc58934c458d2684a0ea0b2'
SOURCE = '23522847bda07875b515a12bc805318237f2c69de14a7ccbe6972577c9f12471'
MANIFEST = 'f40c1b63809d2f07ea498fbbe4638f13a881c0e0e134e531b7ab92a44c0ea9fa'
DIR = 'lean/ec-dlog-lean/'
PREFIX = 'ec-dlog-lean-v1/' + DIR

def require(test, message):
    if not test:
        raise ValueError(message)

def sha(b):
    return hashlib.sha256(b).hexdigest()

def tree(repo):
    raw = subprocess.check_output(['git', '-C', str(repo), 'ls-tree', '-r', '-z',
                                   '--full-tree', COMMIT, '--', DIR])
    result = {}
    for entry in raw.decode().strip('\0').split('\0'):
        head, name = entry.split('\t', 1)
        mode, kind, oid = head.split()
        require(kind == 'blob' and name.startswith(DIR), 'unexpected Git tree record')
        result[name[len(DIR):]] = oid
    return result

def closure(mods, files, root):
    seen = set()
    todo = [root]
    external = set()
    while todo:
        key = todo.pop()
        if key in seen:
            continue
        if key not in mods:
            external.add(key.split('.')[0])
            continue
        seen.add(key)
        code = files[mods[key]].decode()
        todo.extend(re.findall(r'^(?:(?:public|private|meta) +)*import +([^\s]+)', code, re.M))
    require(external == {'Mathlib'}, 'unexpected external imports')
    print('Local source imports including', root, len(seen))
    return {mods[key] for key in seen}

def main(repo, archive):
    require(sha(archive.read_bytes()) == SOURCE, 'unexpected source ZIP')
    with zipfile.ZipFile(archive) as z:
        files = {k[len(PREFIX):]:z.read(k) for k in z.namelist() if k.startswith(PREFIX)}
    blobs = {k:hashlib.sha1(b'blob '+str(len(s)).encode()+b'\0'+s).hexdigest()
             for k,s in files.items()}
    require(blobs == tree(repo), 'source ZIP and Git tree differ')
    print('Matched',len(files),'Git blobs below',DIR,'at',COMMIT)
    content = files['checks/logs/modules.sha256']
    require(sha(content)==MANIFEST, 'unexpected module manifest')
    manifest = {}
    for line in content.decode().splitlines():
        h, name = line.split('  ', 1)
        require(name not in manifest and sha(files[name]) == h, 'bad inventory entry '+name)
        manifest[name] = h
    print('Matched',len(manifest),'module SHA-256 digests, inventory',MANIFEST)
    mods = {}
    for path in files:
        if path.endswith('.lean'):
            key = path.removesuffix('.lean').replace('/','.')
            for prefix in ['certified.','formal.','auxiliary.']:
                key = key.removeprefix(prefix)
            require(key not in mods, 'ambiguous module '+key)
            mods[key] = path
    spec = closure(mods, files, 'ECSolve.Specification')
    full = closure(mods, files, 'ECSolve.Verification')
    require(spec < full == set(manifest), 'import closure differs from inventory')
    print('PASS  Source inventory and local import closure agree.')
    print('Scope: imports parsed line-by-line for this pinned release. No Lean compilation.')

if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('repo',type=Path,help='local kzoacn/math Git clone with tag ec-dlog-lean-v1')
    ap.add_argument('archive',type=Path,help='release ec-dlog-lean-source.zip')
    args = ap.parse_args()
    main(args.repo,args.archive)
