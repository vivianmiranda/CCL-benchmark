"""Omit three unused eager cluster imports in the isolated Firecrown env.

The forecast factory, two-point implementations and numerical settings are
unchanged. This avoids requiring Healpy/CLMM solely to import the unrelated
cluster likelihoods. The original initializer and exact edit are recorded.
"""
import ast
import difflib
import hashlib
import json
from pathlib import Path
import firecrown

target=Path(firecrown.__file__).parent/'likelihood/__init__.py'
source=target.read_text(); lines=source.splitlines(keepends=True)
omit=set(); names=[]
for node in ast.parse(source).body:
    if isinstance(node,ast.ImportFrom) and node.module and node.module.startswith('firecrown.likelihood._binned_cluster'):
        omit.update(range(node.lineno-1,node.end_lineno)); names.extend(n.name for n in node.names)
if omit:
    result=''.join(line for i,line in enumerate(lines) if i not in omit)
    for name in names: result=result.replace('    "'+name+'",\n','')
    out=Path(__file__).resolve().parent/'results/20261126/forecast'
    out.mkdir(parents=True,exist_ok=True)
    (out/'unused_cluster_imports.patch').write_text(''.join(difflib.unified_diff(source.splitlines(True),result.splitlines(True),fromfile='original/likelihood/__init__.py',tofile='isolated/likelihood/__init__.py')))
    (out/'import_patch.json').write_text(json.dumps(dict(original_sha256=hashlib.sha256(source.encode()).hexdigest(),patched_sha256=hashlib.sha256(result.encode()).hexdigest(),removed_imports=names),indent=2)+'\n')
    target.write_text(result)

# The SACC tracers already contain n(z); the NumCosmo redshift generator is unused.
target=Path(firecrown.__file__).parent/'generators/__init__.py'
source=target.read_text(); lines=source.splitlines(keepends=True); omit=set(); names=[]
for node in ast.parse(source).body:
    if isinstance(node,ast.ImportFrom) and node.module=='_inferred_galaxy_zdist':
        omit.update(range(node.lineno-1,node.end_lineno)); names.extend(n.name for n in node.names)
if omit:
    result=''.join(line for i,line in enumerate(lines) if i not in omit)
    for name in names: result=result.replace('    "'+name+'",\n','')
    out=Path(__file__).resolve().parent/'results/20261126/forecast'
    out.mkdir(parents=True,exist_ok=True)
    (out/'unused_nz_generator_imports.patch').write_text(''.join(difflib.unified_diff(source.splitlines(True),result.splitlines(True),fromfile='original/generators/__init__.py',tofile='isolated/generators/__init__.py')))
    target.write_text(result)
