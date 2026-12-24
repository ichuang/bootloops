"""Known-answer test of the classical Keccak-f[1600] model in gf2logic (the oracle the
benchmark-08 circuit is checked against), using hashlib's SHA3 as an independent reference:
SHA3-256 and SHA3-512 of several messages, sponge built here from keccak_round alone."""
import hashlib

from ftqc_lppm.reference.gf2logic import keccak_round


def sha3(msg: bytes, out_bits: int) -> bytes:
    rate = (1600 - 2 * out_bits) // 8
    m = bytearray(msg) + b"\x06"
    while len(m) % rate:
        m += b"\x00"
    m[-1] |= 0x80
    S = [0] * 1600
    for off in range(0, len(m), rate):
        for j, byte in enumerate(m[off:off + rate]):
            for i in range(8):
                S[8 * j + i] ^= (byte >> i) & 1
        for ir in range(24):
            S = keccak_round(S, ir)
    return bytes(sum(S[8 * j + i] << i for i in range(8)) for j in range(out_bits // 8))


def main():
    for msg in [b"", b"abc", bytes(range(200))]:
        for nb, ref in [(256, hashlib.sha3_256), (512, hashlib.sha3_512)]:
            assert sha3(msg, nb) == ref(msg).digest(), (msg[:8], nb)
    print("keccak KAT PASS")


main()
