"""Opt-in PBP3 driver with exact Guided Frontier in the same process."""

import argparse
import ctypes
from decimal import Decimal
from fractions import Fraction
import json
import os
from pathlib import Path
import sys

from .frontier_decode import Decoder
from .frontier_library import FrontierLibrary


PBP3_CALLBACK = ctypes.CFUNCTYPE(
    ctypes.c_int, ctypes.POINTER(ctypes.c_int), ctypes.c_size_t,
    ctypes.POINTER(ctypes.c_int64), ctypes.c_size_t,
    ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_uint64),
)


class GuidedProposal:
    def __init__(self, model, frontier_library):
        self.model = model
        self.library_path = frontier_library
        self.decoder = None
        self.error = None

    def prepare(self, count):
        with self.model.open() as f:
            raw = json.load(f, parse_float=Decimal)
        columns = [(sum(1 << d for d in detectors), label, Fraction(p))
                   for p, detectors, label in raw["mechanisms"]]
        library = FrontierLibrary(self.library_path)
        decoder = Decoder(columns, raw["num_detectors"], raw["num_observables"],
                          binary=library.sweep, bp_binary=library.bp,
                          transfer_binary=library.transfer)
        decoder._prepare()
        if len(decoder.models) != 1 or decoder.models[0][0] is None or len(decoder.models[0][1]) != count:
            raise ValueError("Frontier and PBP3 linked target groups differ")
        self.decoder = decoder

    def __call__(self, syndrome, syndrome_size, weights, count, columns, label):
        try:
            if self.decoder is None:
                self.prepare(count)
            mask = sum(1 << syndrome[i] for i in range(syndrome_size))
            result = self.decoder.decode(mask, "fr_guided", evidence={"weights": weights[:count]})
            witness = result["evidence"]["witness"]
            if witness is None:
                return -1
            ids = witness["columns"]
            if len(ids) > count:
                raise ValueError("Frontier witness exceeds linked target width")
            for i, value in enumerate(ids):
                columns[i] = value
            label[0] = witness["label"]
            return len(ids)
        except Exception as error:
            # Preserve the Python error without letting an exception escape ctypes.
            self.error = error
            return -2


def run(model, decoder_library, frontier_library, *, stock_on_unsupported_sector=False):
    library = ctypes.CDLL(str(decoder_library.resolve(strict=True)))
    decode = library.pbp3_decode_model
    decode.argtypes = (ctypes.c_char_p, PBP3_CALLBACK)
    decode.restype = ctypes.c_int
    proposal = GuidedProposal(model, frontier_library)
    callback = PBP3_CALLBACK(proposal)
    os.environ["UHR_TELE_PRESET"] = "pbp3_research"
    status = decode(os.fsencode(model), callback)
    if proposal.error is not None:
        print(f"PBP3 Guided Frontier: {proposal.error}", file=sys.stderr)
    if status == 3 and stock_on_unsupported_sector:
        print("PBP3: unsupported sector structure, using stock PX1 for this model", file=sys.stderr, flush=True)
        os.environ["UHR_TELE_PRESET"] = "dmem_relay_px1"
        return decode(os.fsencode(model), PBP3_CALLBACK())
    return status


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("model", type=Path)
    parser.add_argument("--decoder-library", type=Path, required=True)
    parser.add_argument("--frontier-library", type=Path, required=True)
    parser.add_argument("--stock-on-unsupported-sector", action="store_true")
    args = parser.parse_args()
    raise SystemExit(run(args.model, args.decoder_library, args.frontier_library,
                         stock_on_unsupported_sector=args.stock_on_unsupported_sector))


if __name__ == "__main__":
    main()
