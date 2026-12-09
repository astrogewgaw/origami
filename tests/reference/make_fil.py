#!/usr/bin/env python
"""
Write the small synthetic SIGPROC filterbank fixtures used by origami's reader tests.

    python tests/reference/make_fil.py

Each file has NCHANS channels and NSAMP time samples. The value of channel c (in file order)
at time sample t is

    v(t, c) = (7 * t + 3 * c) % 2**nbits          for nbits = 1, 2, 4, 8
    v(t, c) = 0.5 * (7 * t + 3 * c) - 11.0        for nbits = 32 (float32)

Sub-byte samples are packed least significant bits first, as in SIGPROC.
"""

import os
import struct

import numpy as np

OUTDIR = os.path.join(os.path.dirname(__file__), "..", "data", "sigproc")
NCHANS = 16
NSAMP = 37


def put_str(s):
    b = s.encode()
    return struct.pack("<i", len(b)) + b


def header(nbits, foff):
    h = put_str("HEADER_START")
    h += put_str("source_name") + put_str("FAKE_PSR")
    for key, val in [("telescope_id", 7), ("machine_id", 9), ("data_type", 1),
                     ("nchans", NCHANS), ("nbits", nbits), ("nifs", 1)]:
        h += put_str(key) + struct.pack("<i", val)
    fch1 = 1500.0 if foff < 0 else 1200.0
    for key, val in [("fch1", fch1), ("foff", foff), ("tstart", 60000.5), ("tsamp", 6.4e-5),
                     ("src_raj", 123456.7), ("src_dej", -301530.0)]:
        h += put_str(key) + struct.pack("<d", val)
    h += put_str("HEADER_END")
    return h


def values(nbits):
    t = np.arange(NSAMP)[:, None]
    c = np.arange(NCHANS)[None, :]
    if nbits == 32:
        return (0.5 * (7 * t + 3 * c) - 11.0).astype(np.float32)
    return ((7 * t + 3 * c) % (1 << nbits)).astype(np.uint8)


def pack(v, nbits):
    if nbits == 32:
        return v.astype("<f4").tobytes()
    if nbits == 8:
        return v.tobytes()
    flat = v.ravel()
    per = 8 // nbits
    out = np.zeros(flat.size // per, dtype=np.uint8)
    for k in range(per):
        out |= (flat[k::per] << (k * nbits)).astype(np.uint8)
    return out.tobytes()


def main():
    os.makedirs(OUTDIR, exist_ok=True)
    for nbits in (1, 2, 4, 8, 32):
        for foff, tag in ((-1.5, "desc"), (1.5, "asc")):
            fname = os.path.join(OUTDIR, f"fake_{nbits}bit_{tag}.fil")
            with open(fname, "wb") as f:
                f.write(header(nbits, foff))
                f.write(pack(values(nbits), nbits))
    print(f"Fixtures written to {os.path.realpath(OUTDIR)}")


if __name__ == "__main__":
    main()
