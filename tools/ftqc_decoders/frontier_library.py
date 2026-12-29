"""Opt-in exact Frontier kernels in the calling Python process."""

import ctypes
from functools import partial
from pathlib import Path


class FrontierLibrary:
    """Load the separately built C++ kernels. Calls are synchronous and single-threaded."""

    def __init__(self, path):
        self._library = ctypes.CDLL(str(Path(path).resolve(strict=True)))
        self._call = self._library.gfi_library_call
        self._call.argtypes = (
            ctypes.c_int, ctypes.c_char_p, ctypes.c_char_p,
            ctypes.POINTER(ctypes.c_void_p), ctypes.POINTER(ctypes.c_void_p),
            ctypes.POINTER(ctypes.c_void_p),
        )
        self._call.restype = ctypes.c_int
        self._free = self._library.gfi_library_free
        self._free.argtypes = (ctypes.c_void_p,)
        self._free.restype = None
        self.sweep = partial(self._run, 0)
        self.bp = partial(self._run, 1)
        self.transfer = partial(self._run, 2)

    def _run(self, engine, request, costs=None):
        reply, witness, error = ctypes.c_void_p(), ctypes.c_void_p(), ctypes.c_void_p()
        result = self._call(engine, request.encode(), costs.encode() if costs is not None else None,
                            ctypes.byref(reply), ctypes.byref(witness), ctypes.byref(error))
        try:
            if result:
                message = ctypes.string_at(error).decode() if error.value else "native error"
                raise RuntimeError(f"Frontier engine {engine}: {message}")
            return ctypes.string_at(reply).decode(), ctypes.string_at(witness).decode() if witness.value else ""
        finally:
            for pointer in (reply, witness, error):
                self._free(pointer)
