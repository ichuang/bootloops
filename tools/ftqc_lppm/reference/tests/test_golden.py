"""Golden test: every reference compute witness, rebuilt from this package, must equal the frozen
R1 witness of the campaign (sha256 of the canonical JSON with the DAG-assigned batch_id/state_idx
blanked). Catches defects that keep the function right but change the schedule or the volume.
Needs LPPM_COMP (competition tree at commit 85910c9); 09 also needs LPPM_BP_AES. Skips otherwise."""
import hashlib
import json
import os
import sys
from pathlib import Path

from ftqc_lppm.reference.build import build_compute

GOLDEN = {
    "01_qrom_4096x32": "fea87a3b4c284ca54132fdd0ee83d4234e1183df30f272f831266e8750e166b7",
    "02_lcu_select_256x64": "b21080b9d209538df17e505070da78d3249f41019daa5dc7cc47a96b1bd4e5c4",
    "03_chemistry_walk_1024": "53b0e03ff269bd33bfe6cbbd5679a1e0b18fe45f7845dabdcce20eb7633837b6",
    "04_chemistry_thc_512": "51a02bb91ff1bd8f1227560a72d38c38fefe4790c3e3698526793adbaced5c10",
    "05_chemistry_normsq3d_16": "2df289152d5e3d980302a01be50e078bb02988ec1afd71328abecc8149e01b51",
    "06_antisym_sort_8x8": "2fb7011625b80b72f74b5bd07a97e011d2d17f14c0954179dbe4a6bd27f94d5a",
    "07_pqc_mq_48x96": "bef7d3143f422aa3c5afce2d6b1517f9563afb7e25866ed6e3758748b2b55aac",
    "08_keccak_round_1600": "1de4ab8aae32c6d970aff3bfebb55ccfafb0fb30dec8da781922ca9748c4d05d",
    "09_aes128_subbytes": "7b2a63955ca6d2150928036db671722d12a5a4944168dd195189bf319896c4f2",
    "10_pqc_kyber_dot8": "f6f0ed4f26d739751c0b4a2339c6cf110e97dc96b594c6e2ce5ed658f6b47de3",
    "11_ecc_p256_cmodadd": "dd25455c071e0c54fd31db022a39925048936f92f1863425041d2ed04811f3c8",
    "12_shor_win_modmul_256": "e811af66dd88cb922e33110caf66099aa8087076ca3da84bbcff01be85b36b94",
    "13_gf2_inversion_24": "32674ee849fa3898b06ff529dd764aa5867b002b03ec98fbbdb8ea78eac0bc57",
    "14_int_mul_32": "316d43f83b0f01141c348a3ec5969fa91a378b5acc6bb06c6352eee5414d1b23",
    "15_gf2_matmul_12": "1761d12e8c65c115832a1df0d7e09fbec06f34991bfdbb64469be0b5c3b18e61",
}


def canon(c):
    for cyc in c["cycles"]:
        for op in cyc.get("alloc", []):
            if op.get("op") == "MAGIC_IN":
                op["batch_id"] = None
                op["state_idx"] = None
    return hashlib.sha256(json.dumps(c, separators=(",", ":"), sort_keys=True).encode()).hexdigest()


def main():
    comp = os.environ.get("LPPM_COMP")
    if not comp or not Path(comp).is_dir():
        print("SKIP: LPPM_COMP not set")
        return
    bad = []
    n = 0
    for b, want in GOLDEN.items():
        if b.startswith("09_") and not os.environ.get("LPPM_BP_AES"):
            continue
        p = build_compute(b, Path(comp))
        got = canon(p.finish(b, "reference:" + b))
        n += 1
        if got != want:
            bad.append(b)
    if bad:
        print("FAIL golden:", bad)
        sys.exit(1)
    print(f"golden PASS ({n} benchmarks)")


main()
