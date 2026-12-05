"""Optional run-time shims for the hyperion binaries that powderday drives.

Only one exists: the HDF5 chunk cap (h5_chunk_cap.c), which lets hyperion
write the frequency-resolved specific energy ('specific_energy_nu') of models
that are too large for a single HDF5 chunk (4 GiB).  See the header of
h5_chunk_cap.c and docs/troubleshooting.rst for the background.

It is switched on with HYPERION_H5_CHUNK_SHIM = True in parameters_master.
Nothing here is imported, built or loaded unless that parameter is set.
"""
from __future__ import print_function
import os
import subprocess
import sys
from contextlib import contextmanager

HERE = os.path.dirname(os.path.abspath(__file__))
SOURCE = os.path.join(HERE, 'h5_chunk_cap.c')
LIBNAME = 'libpd_h5_chunk_cap.so'

# HDF5 refuses chunks of 2^32 bytes or more
HDF5_CHUNK_LIMIT_BYTES = 2**32


def _candidate_dirs():
    """Where the compiled library may live: next to the source if that is
    writable (a user install), otherwise a per-user cache directory."""
    cache = os.path.join(os.environ.get('XDG_CACHE_HOME', os.path.expanduser('~/.cache')), 'powderday')
    return [HERE, cache]


def chunk_cap_library():
    """Path of the compiled shim if it exists and is newer than its source, else None."""
    for d in _candidate_dirs():
        lib = os.path.join(d, LIBNAME)
        if os.path.exists(lib) and os.path.getmtime(lib) >= os.path.getmtime(SOURCE):
            return lib
    return None


def build_chunk_cap(verbose=True):
    """Compile h5_chunk_cap.c into a shared library and return its path.

    Needs only a C compiler ($CC, default 'cc'); no HDF5 headers.  Raises
    RuntimeError with the compiler output if the build fails."""
    lib = chunk_cap_library()
    if lib is not None:
        return lib
    if not sys.platform.startswith('linux'):
        raise RuntimeError("[hyperion_shims]: the HDF5 chunk-cap shim relies on LD_PRELOAD and is "
                           "only supported on Linux (platform is '%s')" % sys.platform)
    cc = os.environ.get('CC', 'cc')
    last_err = None
    for d in _candidate_dirs():
        try:
            os.makedirs(d, exist_ok=True)
            lib = os.path.join(d, LIBNAME)
            cmd = [cc, '-O2', '-fPIC', '-shared', SOURCE, '-o', lib, '-ldl']
            out = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True)
            if out.returncode == 0 and os.path.exists(lib):
                if verbose:
                    print('[hyperion_shims]: built %s' % lib)
                return lib
            last_err = '%s\n%s' % (' '.join(cmd), out.stdout)
        except OSError as e:          # directory not writable, compiler missing, ...
            last_err = repr(e)
    raise RuntimeError('[hyperion_shims]: could not build the HDF5 chunk-cap shim:\n%s' % last_err)


@contextmanager
def chunk_cap_preloaded(verbose=True):
    """Context manager: hyperion processes started inside the block have the
    chunk-cap shim loaded.  The environment is restored on exit, so nothing
    else that powderday launches is affected."""
    lib = build_chunk_cap(verbose=verbose)
    old = os.environ.get('LD_PRELOAD')
    os.environ['LD_PRELOAD'] = lib if not old else lib + ':' + old
    if verbose:
        print('[hyperion_shims]: HDF5 chunk-cap shim active for this hyperion run (%s)' % lib)
    try:
        yield lib
    finally:
        if old is None:
            os.environ.pop('LD_PRELOAD', None)
        else:
            os.environ['LD_PRELOAD'] = old
