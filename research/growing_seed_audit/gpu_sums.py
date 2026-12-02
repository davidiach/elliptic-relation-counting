"""Computational kernels for the fixed public seed replay; requires an OpenCL GPU."""

import ctypes as C
from ctypes import c_void_p as ptr, c_size_t as size, c_uint as uint, c_int as integer
from pathlib import Path
import json
import sys
import time
import numpy as np

P, R, T = 4190677, 4194403, 8186
ROOT = 2
SRC = r"""
#define P 4190677
#define R 4194403
#define T 8186
inline int diff(int a,int b){int d=abs(a-b);return min(d,R-d);}
__kernel void histogram(__global const int2* pts,__global const int* at,__global const short* h,
                        __global const int* ds,__global int* output,int n,int chunks) {
    int off=get_local_id(0), seg=get_group_id(0), j=get_group_id(1);
    int d=ds[j];int value=0;
    for(int k=seg*128+off;k<n;k+=128*chunks){
        int2 u=pts[k];int g=at[u.x+d];if(g>=0)value+=h[diff(u.y,g)];
    }
    __local int sums[128];sums[off]=value;barrier(CLK_LOCAL_MEM_FENCE);
    for(int k=64;k;k>>=1){if(off<k)sums[off]+=sums[off+k];barrier(CLK_LOCAL_MEM_FENCE);}
    if(!off)output[j*chunks+seg]=sums[0];
}
__kernel void shifts(__global const int* at,__global const short* h,__global int2* output,
                     int start,int count){
    int t=start+get_global_id(0);if(t>=start+count)return;int g=at[t],a=0,b=0;
    if(g>=0){
        for(int j=1;j<T;j++){int x=at[t+j],y=at[t+P-j];if(x>=0)a+=h[diff(g,x)];if(y>=0)b+=h[diff(g,y)];}
    }
    output[t-start]=(int2)(a,b);
}
"""


class GPU:
    def __init__(self):
        self.cl = (
            C.WinDLL("OpenCL") if sys.platform == "win32" else C.CDLL("libOpenCL.so.1")
        )

        def fn(name, rest, *args):
            f = getattr(self.cl, name)
            f.restype = rest
            f.argtypes = args
            return f

        def ck(v):
            if v:
                raise RuntimeError(("OpenCL", v))

        self.ck = ck
        pi = C.POINTER(integer)
        pp = C.POINTER(ptr)
        ps = C.POINTER(size)
        pu = C.POINTER(uint)
        gp = fn("clGetPlatformIDs", integer, uint, pp, pu)
        n = uint()
        ck(gp(0, None, C.byref(n)))
        plat = (ptr * n.value)()
        ck(gp(n, plat, None))
        gd = fn("clGetDeviceIDs", integer, ptr, C.c_ulonglong, uint, pp, pu)
        info = fn("clGetDeviceInfo", integer, ptr, uint, size, ptr, ps)
        dev = None
        for pl in plat:
            devlist = (ptr * 16)()
            cnt = uint()
            if gd(pl, 4, 16, devlist, C.byref(cnt)):
                continue
            for d in list(devlist)[: cnt.value]:
                name = C.create_string_buffer(512)
                ck(info(d, 0x102B, 512, name, None))
                if b"NVIDIA" in name.value:
                    dev = d
                    break
            if dev:
                break
        if not dev:
            raise RuntimeError("No NVIDIA OpenCL device")
        device = ptr(dev)
        err = integer()
        context = fn("clCreateContext", ptr, ptr, uint, pp, ptr, ptr, pi)(
            None, 1, C.byref(device), None, None, C.byref(err)
        )
        ck(err.value)
        self.context = context
        self.queue = fn("clCreateCommandQueue", ptr, ptr, ptr, C.c_ulonglong, pi)(
            context, device, 0, C.byref(err)
        )
        ck(err.value)
        source = C.c_char_p(SRC.encode())
        prog = fn(
            "clCreateProgramWithSource", ptr, ptr, uint, C.POINTER(C.c_char_p), ps, pi
        )(context, 1, C.byref(source), None, C.byref(err))
        ck(err.value)
        build = fn("clBuildProgram", integer, ptr, uint, pp, C.c_char_p, ptr, ptr)
        val = build(prog, 1, C.byref(device), None, None, None)
        if val:
            out = C.create_string_buffer(65536)
            fn("clGetProgramBuildInfo", integer, ptr, ptr, uint, size, ptr, ps)(
                prog, device, 0x1183, 65536, out, None
            )
            raise RuntimeError(out.value)
        self.program = prog
        self.create_kernel = fn("clCreateKernel", ptr, ptr, C.c_char_p, pi)
        self.alloc = fn("clCreateBuffer", ptr, ptr, C.c_ulonglong, size, ptr, pi)
        self.arg = fn("clSetKernelArg", integer, ptr, uint, size, ptr)
        self.launch = fn(
            "clEnqueueNDRangeKernel",
            integer,
            ptr,
            ptr,
            uint,
            ps,
            ps,
            ps,
            uint,
            ptr,
            ptr,
        )
        self.copy = fn(
            "clEnqueueReadBuffer",
            integer,
            ptr,
            ptr,
            uint,
            size,
            size,
            ptr,
            uint,
            ptr,
            ptr,
        )
        self.write = fn(
            "clEnqueueWriteBuffer",
            integer,
            ptr,
            ptr,
            uint,
            size,
            size,
            ptr,
            uint,
            ptr,
            ptr,
        )

    def buf(self, v):
        e = integer()
        if isinstance(v, int):
            obj = self.alloc(self.context, 1, v, None, C.byref(e))
        else:
            assert v.flags.c_contiguous
            obj = self.alloc(self.context, 4 | 32, v.nbytes, v.ctypes.data, C.byref(e))
        self.ck(e.value)
        return ptr(obj)

    def kernel(self, name):
        e = integer()
        obj = self.create_kernel(self.program, name.encode(), C.byref(e))
        self.ck(e.value)
        return obj

    def run(self, k, args, global_shape, local_shape):
        for i, a in enumerate(args):
            if not isinstance(a, ptr):
                a = integer(a)
            self.ck(self.arg(k, i, C.sizeof(a), C.byref(a)))
        dim = len(global_shape)
        cls = size * dim
        self.ck(
            self.launch(
                self.queue,
                k,
                dim,
                None,
                cls(*global_shape),
                cls(*local_shape),
                0,
                None,
                None,
            )
        )

    def get(self, b, v):
        self.ck(self.copy(self.queue, b, 1, 0, v.nbytes, v.ctypes.data, 0, None, None))


def hist(path, tag, limit=None):
    now = time.monotonic()
    idx = np.fromfile(path / "index.bin", np.int32)
    xs = np.flatnonzero(idx >= 0).astype(np.int32)
    pts = np.column_stack((xs, idx[xs])).astype(np.int32)
    raw = np.fromfile(path / (tag + ".bin"), np.int32)
    h0 = int(raw[1])
    h = raw.astype(np.int64) - h0
    assert np.array_equal(h[1:], h[:0:-1]) and max(abs(h[1:])) < 32767
    h[0] = 0
    if tag == "same":
        # The order-three automorphism (x,y)->(zeta*x,y) preserves parity and scales the cyclic point index.
        zeta = pow(ROOT, (P - 1) // 3, P)
        assert zeta != 1
        sample = xs[:1000]
        unit = (
            int(idx[(int(sample[0]) * zeta) % P]) * pow(int(idx[sample[0]]), -1, R) % R
        )
        assert np.all(
            idx[(xs.astype(np.int64) * zeta) % P]
            == (idx[xs].astype(np.int64) * unit) % R
        )
        assert np.array_equal(raw, raw[(np.arange(R, dtype=np.int64) * unit) % R])
        factors = [1, zeta, zeta * zeta % P]
    else:
        factors = [1]
    dx = np.arange(1, (P + 1) // 2, dtype=np.int64)
    selected = np.ones(dx.size, dtype=bool)
    for k in factors[1:]:
        u = (dx * k) % P
        selected &= dx <= np.minimum(u, P - u)
    dx = dx[selected].astype(np.int32)
    if limit:
        dx = dx[:limit]
    g = GPU()
    k = g.kernel("histogram")
    bp, ba, bh = (
        g.buf(pts),
        g.buf(np.tile(idx, 2)),
        g.buf(h[: R // 2 + 1].astype(np.int16)),
    )
    step = 512
    chunks = 64
    assert ((len(xs) + 128 * chunks - 1) // (128 * chunks)) * 128 * int(
        np.max(np.abs(h))
    ) < 2**31
    ds = g.buf(step * 4)
    out = g.buf(step * chunks * 4)
    res = np.zeros(P, dtype=np.int64)
    for pos in range(0, len(dx), step):
        sub = dx[pos : pos + step]
        g.ck(g.write(g.queue, ds, 1, 0, sub.nbytes, sub.ctypes.data, 0, None, None))
        g.run(
            k,
            [bp, ba, bh, ds, out, len(xs), chunks],
            (128 * chunks, len(sub)),
            (128, 1),
        )
        a = np.empty((len(sub), chunks), np.int32)
        g.get(out, a)
        totals = a.sum(axis=1, dtype=np.int64)
        for u in factors:
            v = sub.astype(np.int64) * u % P
            res[v] = totals
            res[P - v] = totals
        if pos % (step * 128) == 0:
            print(pos, len(dx), round(time.monotonic() - now, 2), flush=True)
    for d in dx[:2]:
        ys = idx[(xs + d) % P]
        good = ys >= 0
        check = int(h[(idx[xs[good]] - ys[good]) % R].sum())
        assert res[d] == check
    if not limit:
        res.tofile(path / (tag + "_hist.bin"))
    print("histogram", tag, len(dx), round(time.monotonic() - now, 2), flush=True)


def windows(path, tag, alpha, outname):
    idx = np.fromfile(path / "index.bin", np.int32)
    a = np.full(P, -1, np.int32)
    x = np.flatnonzero(idx >= 0)
    a[x * int(alpha) % P] = idx[x]
    raw = np.fromfile(path / (tag + ".bin"), np.int32)
    h = raw.astype(np.int64) - int(raw[1])
    h[0] = 0
    assert np.max(np.abs(h)) < 32767
    assert (T - 1) * int(np.max(np.abs(h))) < 2**31
    g = GPU()
    k = g.kernel("shifts")
    ba, bh = g.buf(np.tile(a, 2)), g.buf(h[: R // 2 + 1].astype(np.int16))
    result = np.empty((P, 2), np.int32)
    step = 16384
    bo = g.buf(8 * step)
    for t in range(0, P, step):
        n = min(step, P - t)
        g.run(k, [ba, bh, bo, t, n], ((n + 127) // 128 * 128,), (128,))
        g.get(bo, result[t : t + n])
    for t in np.flatnonzero(a >= 0)[:3]:
        for col, sign in enumerate((1, -1)):
            other = a[(t + sign * np.arange(1, T)) % P]
            other = other[other >= 0]
            assert result[t, col] == int(h[(a[t] - other) % R].sum())
    result.tofile(path / (outname + ".bin"))


if __name__ == "__main__":
    cfg_path = Path(sys.argv[2]) / "config.json"
    if cfg_path.exists():
        cfg = json.loads(cfg_path.read_text())
        P, R, T, ROOT = cfg["p"], cfg["r"], cfg["T"], cfg["root"]
        SRC = (
            SRC.replace("#define P 4190677", "#define P " + str(P))
            .replace("#define R 4194403", "#define R " + str(R))
            .replace("#define T 8186", "#define T " + str(T))
        )
    if sys.argv[1] == "hist":
        hist(
            Path(sys.argv[2]),
            sys.argv[3],
            int(sys.argv[4]) if len(sys.argv) > 4 else None,
        )
    elif sys.argv[1] == "windows":
        windows(Path(sys.argv[2]), *sys.argv[3:])
