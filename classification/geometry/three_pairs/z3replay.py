import ctypes
def solve(source):
    from ctypes.util import find_library
    path=find_library("z3")
    if not path: raise RuntimeError("libz3 was not found")
    lib=ctypes.CDLL(path)
    ptr=ctypes.c_void_p
    for name,args,result in [("mk_config",[],ptr),("mk_context_rc",[ptr],ptr),
                             ("eval_smtlib2_string",[ptr,ctypes.c_char_p],ctypes.c_char_p),
                             ("del_context",[ptr],None),("del_config",[ptr],None)]:
        f=getattr(lib,"Z3_"+name); f.argtypes=args; f.restype=result
    cfg=lib.Z3_mk_config()
    ctx=lib.Z3_mk_context_rc(cfg)
    try:return lib.Z3_eval_smtlib2_string(ctx,source.encode()).decode().strip()
    finally:
        lib.Z3_del_context(ctx)
        lib.Z3_del_config(cfg)


