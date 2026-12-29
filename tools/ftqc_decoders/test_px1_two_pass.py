"""Planted two-pass PX1 checks through the native sparse-card CLI."""
import json
import os
from pathlib import Path
import subprocess
import tempfile
import unittest


STOCK = 'dmem_relay_px1'
TWO = 'dmem_relay_px1_two_pass'
LABEL = (1 << 91) | (1 << 64) | 3
A, B = [0, 1, 2], [3, 4, 5]


def card(rows, width=LABEL.bit_length(), detectors=6):
    return dict(format='sparse-v1', num_detectors=detectors,
                num_observables=width, mechanisms=rows)


def linked(a=A, b=B, label=LABEL):
    # Odd helper parity makes the mixed fault probability 5/6. Its target
    # label group then has probability 19/24, complementing to 5/24.
    # Two independent zero-label copies give 7/32 > 5/24. Keeping just one
    # copy, dropping the syndrome offset, or dropping the label offset can
    # therefore change a prediction.
    return card([['0.0625', a, label], ['0.125', a, 0], ['0.125', a, 0],
                 ['0.0625', b, 0], ['0.25', a+b, label]], label.bit_length())


def mask(ds):
    return sum(1 << d for d in ds)


class TwoPassTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.temp = tempfile.TemporaryDirectory(prefix='px1-two-pass-')
        cls.addClassCleanup(cls.temp.cleanup)
        supplied = os.environ.get('TWO_PASS_BINARY')
        if supplied:
            cls.binary = Path(supplied)
            if not cls.binary.is_absolute() or not os.access(cls.binary, os.X_OK) or not cls.binary.is_file():
                raise ValueError('TWO_PASS_BINARY must be the absolute path of an executable')
        else:
            cls.binary = Path(cls.temp.name) / 'hybrid'
            source = Path(__file__).resolve().parent / 'accel' / 'hybrid_card_decoder.cpp'
            subprocess.run(['g++', '-O2', '-ffp-contract=off', '-std=c++17', '-pthread',
                            str(source), '-o', str(cls.binary)], check=True)

    def invoke(self, model, syndromes, preset=TWO, timing=True, env_extra=None):
        path = Path(self.temp.name) / 'input.json'
        # Mechanisms precede dimensions, exercising deferred decimal mask input.
        path.write_text(json.dumps(model, sort_keys=True))
        env = {k:v for k,v in os.environ.items() if not k.startswith('UHR_')}
        if preset:
            env['UHR_TELE_PRESET'] = preset
        if timing:
            env['UHR_RG_TIMING'] = '1'
        env.update(env_extra or {})
        return subprocess.run([str(self.binary), str(path)], env=env, text=True,
                              input=''.join(f'{s:x}\n' for s in syndromes),
                              capture_output=True, timeout=60)

    def decode(self, model, shots, **kwargs):
        r = self.invoke(model, shots, **kwargs)
        self.assertEqual(r.returncode, 0, r.stderr)
        predictions = [int(x, 16) for x in r.stdout.splitlines()]
        self.assertEqual(len(predictions), len(shots))
        rows = [dict((k, int(v)) for k,v in (s.split('=') for s in l.split()[1:]))
                for l in r.stderr.splitlines() if l.startswith('RG_SHOT ')]
        if kwargs.get('timing', True):
            self.assertEqual([x['shot'] for x in rows], list(range(1, len(shots)+1)))
            self.assertTrue(all(x['ns'] > 0 for x in rows))
            self.assertEqual(sum(l.startswith('RG_INIT ns=') for l in r.stderr.splitlines()), 1)
        else:
            self.assertFalse(rows)
        return predictions, rows

    def test_conditioning_orientation_and_shot_order(self):
        for a,b in [(A,B), (B,A)]:
            label = LABEL | (1 << 267)
            model = linked(a,b,label)
            x, y = mask(a), mask(b)
            # Mixed fault plus a zero-label target fault has syndrome y, label L.
            planted = {0:0, x:0, y:label, x^y:label}
            for shots in ([y, x, y, 0, x^y], [x^y, 0, y, x]):
                for window in ({}, {'UHR_HYBRID_WINDOW':'0'}):
                    with self.subTest(a=a, shots=shots, window=window):
                        values, rows = self.decode(model, shots, env_extra=window)
                        self.assertEqual(values, [planted[s] for s in shots])
                        for s,r in zip(shots,rows):
                            self.assertEqual(r['helper_selected'], int(bool(s & y)))
                            self.assertEqual(r['complemented'], int(bool(s & y)))
                            self.assertEqual((r['fallback'],r['helper_invalid'],r['target_invalid']), (0,0,0))
            # No cost ties in this case, so group/column permutation is immaterial.
            model['mechanisms'].reverse()
            self.assertEqual(self.decode(model,[x,y,x^y])[0], [0,label,label])

    def test_exact_half_and_complemented_helper(self):
        # The only possible parity for each pure group is its own syndrome.
        model = card([['0.5',A,LABEL],['0.75',B,0]])
        shots = [0, mask(A), mask(B), mask(A+B)]
        values, rows = self.decode(model,shots)
        self.assertEqual(values,[0,LABEL,0,LABEL])
        self.assertEqual([r['helper_selected'] for r in rows], [0,0,1,1])
        self.assertTrue(all(r['half'] == r['helper_complemented'] == 1 for r in rows))
        # A shared p=1/2 mechanism requires a product excluding its zero factor.
        # Its probability conditioned on odd/even helper parity is 3/4 or 1/4.
        model = card([[0,A,LABEL],['0.25',A,0],['0.25',B,0],['0.5',A+B,LABEL]])
        values, rows = self.decode(model,shots)
        self.assertEqual(values,[0,0,LABEL,LABEL])
        self.assertEqual([r['complemented'] for r in rows],[0,0,1,1])
        self.assertTrue(all(r['helper_half'] == 1 for r in rows))

    def test_invalid_layouts_and_correction_fallback(self):
        for rows in ([['0.1',A,LABEL],['0.1',B,1]],
                     [['0.1',A,LABEL],['0.1',B,0],['0.1',A+B,1]]):
            result = self.invoke(card(rows), [0])
            self.assertNotEqual(result.returncode, 0)
            self.assertIn('two-pass', result.stderr)
            self.assertFalse(result.stdout)
        model = card([['0.125',A,LABEL],[0,B,0]])
        # A single A detector cannot be corrected by the A triple. The B
        # triple is structurally present but has zero probability.
        shots = [1, mask(B), mask(A+B)]
        values, rows = self.decode(model, shots)
        baseline, _ = self.decode(model, shots, preset=STOCK)
        self.assertEqual(values[1:],baseline[1:])
        self.assertEqual([r['fallback'] for r in rows],[0,1,1])
        self.assertEqual([r['helper_invalid'] for r in rows],[0,1,1])
        self.assertEqual(rows[0]['target_invalid'],1)

    def test_stock_defaults_and_timing(self):
        model = linked()
        shots = [0,mask(A),mask(B),mask(A+B)]
        for preset in (None, STOCK):
            plain, _ = self.decode(model,shots,preset=preset,timing=False)
            measured, rows = self.decode(model,shots,preset=preset)
            self.assertEqual(plain, [0,0,0,LABEL])
            self.assertEqual(measured, plain)
            self.assertTrue(all(r['proposer'] == r['window'] == r['complemented'] == 0 for r in rows))

    def test_bposd_proposer_and_window_counters(self):
        # Detector 1 has no weight-one lookup. Its syndrome is realizable by
        # the [0] and [0,1] pair, with identically zero observable.
        cols = [[0], [0,1], [1,2], [2,3], [3,4], [4], [0,1,2], [2,3,4]]
        model = card([['0.01' if len(ds)<3 else '0.0025',ds,0] for ds in cols], 1, 5)
        shots = [0,1,2,2]
        for w in (0,5):
            settings = dict(UHR_PROOFREAD_ENABLE='1',UHR_PROOFREAD_ARM='BPOSD',
                            UHR_PROOFREAD_FORCE_ALL='1',UHR_TELE_NO_PROJ='1',
                            UHR_HYBRID_WINDOW_TRIGGER='1',UHR_HYBRID_WINDOW=str(w))
            pred, rows = self.decode(model,shots,preset=STOCK,env_extra=settings)
            self.assertEqual(pred,[0]*4)
            self.assertEqual([r['proposer'] for r in rows],[0,0,1,1])
            self.assertTrue(all(r['target_invalid'] == 0 for r in rows))
            self.assertEqual([r['window'] > 0 for r in rows],[False,False,bool(w),bool(w)])

    def test_pbp3_default_conditioning_and_dirty_cache_parity(self):
        # The helper parity changes the winning target label for the same
        # target syndrome. The existing reference recomputes from scratch.
        wide = LABEL | (1 << 267)
        model = linked(label=wide)
        x, y = mask(A), mask(B)
        shots = [x, x, x ^ y, x ^ y, x, x]
        oracle, original = self.decode(model, shots)
        self.assertEqual(oracle, [0, 0, wide, wide, 0, 0])
        self.assertTrue(all("two_pass_attempted" not in row for row in original))
        actual, rows = self.decode(model, shots, preset="pbp3")
        self.assertEqual(actual, oracle)
        self.assertTrue(all(r["two_pass_attempted"] == 1 for r in rows))
        self.assertEqual([r["target_graph_reused"] for r in rows], [0, 1, 0, 1, 0, 1])
        self.assertEqual([r["target_graph_rebuilt"] for r in rows], [1, 0, 1, 0, 1, 0])

    def test_pbp3_default_updates_weights_without_rebuilding(self):
        # Distinct target supports allow the linked priors and offsets to
        # change inside the same graph.
        model = card([["0.1", A, LABEL], ["0.125", [0], 0], ["0.1", B, 0],
                      ["0.25", [0] + B, 0]])
        x, y = mask(A), mask(B)
        for shots in ([0, y, x ^ 1, x ^ y, x, 1 ^ y, 0, y],
                      [y, 0, 1 ^ y, x, x ^ y, x ^ 1, y, 0]):
            expected, oracle = self.decode(model, shots)
            actual, rows = self.decode(model, shots, preset="pbp3")
            self.assertEqual(actual, expected)
            self.assertEqual([r["complemented"] for r in rows],
                             [r["complemented"] for r in oracle])
            self.assertEqual([r["target_graph_reused"] for r in rows], [0] + [1] * 7)
            self.assertEqual([r["target_graph_rebuilt"] for r in rows], [1] + [0] * 7)

    def test_pbp3_default_helper_fallback_retains_cache_and_invalid_target(self):
        model = card([["0.125", A, LABEL], [0, B, 0]])
        shots = [mask(A), mask(B), 1, mask(A)]
        expected, oracle = self.decode(model, shots)
        actual, rows = self.decode(model, shots, preset="pbp3")
        self.assertEqual(actual, expected)
        self.assertEqual([r["target_graph_rebuilt"] for r in rows], [1, 0, 0, 0])
        self.assertEqual([r["target_graph_reused"] for r in rows], [0, 0, 1, 1])
        self.assertEqual([r["helper_invalid"] for r in rows], [0, 1, 0, 0])
        self.assertEqual([r["fallback"] for r in rows], [0, 1, 0, 0])
        self.assertEqual([r["target_invalid"] for r in rows],
                         [r["target_invalid"] for r in oracle])
        self.assertEqual(rows[2]["target_invalid"], 1)

    def test_pbp3_default_small_model_and_pre_input_sector_refusal(self):
        model = linked(label=1)
        shots = [0, mask(B), mask(A+B)]
        actual, rows = self.decode(model, shots, preset="pbp3")
        self.assertEqual(actual, [0, 1, 1])
        self.assertTrue(all(r["two_pass_attempted"] == 1 for r in rows))
        helper = B + [6]
        unsupported = card([["0.125", A, 1], ["0.125", helper, 0],
                            ["0.125", A + helper, 2]], width=2, detectors=7)
        base = self.invoke(unsupported, [])
        cached = self.invoke(unsupported, [], preset="pbp3")
        self.assertEqual((cached.returncode, cached.stdout), (1, ""))
        self.assertEqual(cached.stderr, base.stderr)
        self.assertEqual(cached.stderr.strip(), "ERROR: two-pass mixed mechanism lacks pure CSS lifts")

    def arb_two_pass_env(self, **overrides):
        from .proofreader import ARB_MULTI_ARM, arbiter_env

        proposals = ("bposd", "tel", "relay", "px1_two_pass")
        settings = arbiter_env(arm=ARB_MULTI_ARM, proposers=proposals)
        settings["UHR_TELE_NO_PROJ"] = "1"
        settings.update(overrides)
        return settings

    def arb_two_pass_shots(self, model, shots, settings):
        result = self.invoke(model, shots, preset=STOCK, env_extra=settings)
        self.assertEqual(result.returncode, 0, result.stderr)
        rows = [
            dict(part.split("=", 1) for part in line.split()[1:])
            for line in result.stderr.splitlines() if line.startswith("RG_SHOT ")
        ]
        self.assertEqual(len(rows), len(shots))
        return result.stdout, rows

    def test_arb_two_pass_wide_offer_ties_in_two_components(self):
        model = card([["0.125", A, LABEL], ["0.125", B, 0]])
        shots = [0, mask(A), mask(B), mask(A+B), 1, 1 << B[0]]
        for concurrent in ("0", "1"):
            with self.subTest(concurrent=concurrent):
                settings = self.arb_two_pass_env(UHR_PROOFREAD_CONCURRENT=concurrent)
                baseline = {**settings, "UHR_PROOFREAD_PROPOSERS": "bposd,tel,relay"}
                stock, base_rows = self.arb_two_pass_shots(model, shots, baseline)
                actual, rows = self.arb_two_pass_shots(model, shots, settings)
                self.assertEqual([int(x, 16) for x in stock.splitlines()], [0, LABEL, 0, LABEL, 0, 0])
                self.assertEqual(actual, stock)
                self.assertTrue(all("trial_status" not in row for row in base_rows))
                self.assertEqual([r["trial_status"] for r in rows], [
                    "arb3_fast_path", "arb3_fast_path", "arb3_fast_path",
                    "verified", "target_invalid", "helper_invalid",
                ])
                self.assertEqual([r["trial_offered"] for r in rows], ["0", "0", "0", "2", "0", "0"])
                self.assertTrue(all(r["trial_selected"] == "0" for r in rows))
                self.assertEqual([int(r["trial_prediction"], 16) for r in rows if "trial_prediction" in r],
                                 [LABEL])

    def test_arb_two_pass_complemented_helper_lift_depends_on_projection(self):
        model = card([["0.125", A, LABEL], ["0.75", B, 0], ["0.1", [B[0]], 0]])
        shots = [mask(A+B), mask(A+B) ^ (1 << B[0])]
        settings = self.arb_two_pass_env()
        unprojected, rows = self.arb_two_pass_shots(model, shots, settings)
        self.assertTrue(all(r["trial_status"] == "missing_lift" for r in rows))
        self.assertTrue(all(r["helper_complemented"] == "1" for r in rows))
        self.assertTrue(all(r["trial_offered"] == "0" and "trial_prediction" not in r for r in rows))
        projected, rows = self.arb_two_pass_shots(model, shots, {**settings, "UHR_TELE_NO_PROJ": "0"})
        self.assertEqual(unprojected, projected)
        self.assertEqual([int(x, 16) for x in projected.splitlines()], [LABEL, LABEL])
        self.assertTrue(all(r["trial_status"] == "verified" and r["trial_offered"] == "1" for r in rows))
        self.assertEqual([int(r["trial_prediction"], 16) for r in rows], [LABEL, LABEL])

    def test_arb_two_pass_preserves_stock_deferred_mask_limit(self):
        wide = LABEL | (1 << 267)
        model = card([["0.125", A, wide], ["0.125", B, 0]], width=wide.bit_length())
        shots = [mask(A), mask(A+B)]
        settings = self.arb_two_pass_env()
        baseline = {**settings, "UHR_PROOFREAD_PROPOSERS": "bposd,tel,relay"}
        stock, _ = self.arb_two_pass_shots(model, shots, baseline)
        actual, rows = self.arb_two_pass_shots(model, shots, settings)
        self.assertEqual([int(x, 16) for x in stock.splitlines()], [LABEL, LABEL])
        self.assertEqual(actual, stock)
        self.assertEqual([r["trial_status"] for r in rows], ["arb3_fast_path", "missing_lift"])

    def test_arb_two_pass_refuses_incompatible_configuration_and_models_at_load(self):
        settings = self.arb_two_pass_env()
        tests = (
            (linked(), {**settings, "UHR_PROOFREAD_ARM": "ARB_TEL"}, "B4_CONFIG_UNSUPPORTED"),
            (linked(), {**settings, "UHR_PROOFREAD_NO_ARBITER": "1"}, "B4_CONFIG_UNSUPPORTED"),
            (linked(), {**settings, "UHR_HYBRID_WINDOW": "1"}, "B4_CONFIG_UNSUPPORTED"),
            (card([["0.125", [0], 1], ["0.125", [1], 0]], 1, 2),
             settings, "B4_MODEL_UNSUPPORTED"),
            (card([["0.125", A, LABEL], ["0.125", B, 1]]), settings, "B4_SECTOR_UNSUPPORTED"),
        )
        for model, env, reason in tests:
            with self.subTest(reason=reason):
                result = self.invoke(model, [], preset=STOCK, env_extra=env)
                self.assertEqual((result.returncode, result.stdout), (1, ""))
                self.assertIn("ERROR: " + reason + ":", result.stderr)
                self.assertNotIn("RG_SHOT ", result.stderr)


if __name__ == '__main__':
    unittest.main()
