"""Codex: compile the reviewed donor equations without editing the donor file.

Mechanical substitutions remove dataclass/dictionary dispatch only. Parity is
tested against the original Python function at randomized states and inputs.
Source SHA and generated kernel text are exportable; no equation fit.
"""
from collections import namedtuple
from dataclasses import asdict
import inspect,re,ast
import numpy as np
from numba import njit

def compatible(src):
 class T(ast.NodeTransformer):
  def visit_Call(self,node):
   self.generic_visit(node)
   if isinstance(node.func,ast.Name) and node.func.id=='dict' and node.keywords and not node.args:
    return ast.copy_location(ast.Dict(keys=[ast.Constant(x.arg) for x in node.keywords],values=[x.value for x in node.keywords]),node)
   if isinstance(node.func,ast.Attribute) and node.func.attr in ('stack','concatenate') and node.args and isinstance(node.args[0],ast.List):
    vals=node.args[0].elts
    vals=[ast.Call(func=ast.Attribute(value=ast.Name(id='np',ctx=ast.Load()),attr='array',ctx=ast.Load()),args=[v],keywords=[]) if isinstance(v,ast.List) else v for v in vals]
    node.args[0]=ast.Tuple(elts=vals,ctx=ast.Load())
   return node
 return ast.unparse(ast.fix_missing_locations(T().visit(ast.parse(src))))

def build(M):
 ns=dict(np=np,DAY=M.DAY,HOUR=M.HOUR,TINY=M.TINY,ZMOL=M.ZMOL,NP=M.NP,NL=M.NL,NTOTAL=M.NTOTAL,NSTATE=M.NSTATE)
 for name in ('_rates','energy_gate','functional'):
  src=compatible(inspect.getsource(getattr(M,name)).replace(', float)',', np.float64)'));exec(compile(src,__file__,'exec'),ns)
  ns[name]=njit(ns[name])
 @njit
 def split(y):
  z=y[:21].reshape(3,7)
  return z[:,0],z[:,1],z[:,2],z[:,3],z[:,4],z[:,5],z[:,6],y[21]
 ns['_split']=split
 src=inspect.getsource(M.flows)
 src=re.sub(r"    get = .*\n",'',src)
 src=re.sub(r"get\('([^']+)'\)",r'c.\1',src)
 src=src.replace('inputs.arrays() if isinstance(inputs, Inputs) else inputs','inputs')
 src=src.replace("sum(atp_parts.values())","atp_parts['import_ATP']+atp_parts['proteolysis_ATP']+atp_parts['engulfment_ATP']+atp_parts['transport_ATP']")
 src=src.replace('B_target = float(np.clip(','B_target = min(max(').replace('0., p.biogenesis_max_drive))','0.), p.biogenesis_max_drive)')
 # Numba requires explicit float64 rather than the Python float class here.
 src=src.replace(', float)',', np.float64)')
 src=compatible(src);exec(compile(src,__file__,'exec'),ns);ns['flows']=njit(ns['flows'])
 packsrc=compatible(inspect.getsource(M.pack));exec(compile(packsrc,__file__,'exec'),ns);ns['pack']=njit(ns['pack'])
 wrapper='''def evaluate(y,inputs,grants,p,c):
 f=flows(y,inputs,grants,p,c)
 return pack(f),np.stack((f['biogenesis_request'],f['biogenesis'],f['proteolysis'],f['aa_return'],f['lysosome_delivery'],f['ATP_request'],f['GTP_request'],f['damage'],f['engulfment']))
'''
 exec(compile(wrapper,__file__,'exec'),ns);evaluate=njit(ns['evaluate'])
 return evaluate,src+'\n'+packsrc+'\n'+wrapper

_types={}
def prepare(M,p,ref):
 key=tuple(asdict(p))
 if key not in _types:
  _types[key]=(namedtuple('MitoParameters',key),namedtuple('MitoReference','k_damage_s biogenesis_ref_zmol_s k_export_s k_return_terminal_s n_ref M_ref functional_ref'))
 P,R=_types[key]
 pp=P(**asdict(p));rr=R(*(getattr(ref,k) for k in R._fields))
 return pp,rr
