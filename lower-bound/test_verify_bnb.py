import json
from copy import deepcopy
from pathlib import Path
import subprocess
import tempfile
import unittest
from unittest.mock import patch

import verify_bnb as v
from verify_bnb import Fr


LEAF = {'cert': 'leaf.txt', 'N': 6, 'pad': '0'}
CERT = 'w 2 1/3\nd 0 2\nd 1 2\nd 2 2\nd 3 2\n'
ANCHOR = ['0', '1', '-1', '0']
FORM = ['1', '-2', '3', '0']


def slab(form, slopes, children):
    return {'form': form, 'slopes': slopes, 'children': children}


class ManifestTests(unittest.TestCase):
    def test_nested_pairs_and_exact_cut_count(self):
        tree = slab(FORM, ['-1', '2'], [LEAF, slab(ANCHOR, ['1'], [LEAF, LEAF]), LEAF])
        planes, leaves = v.parse_tree({'anchor': ANCHOR, 'tree': tree})
        self.assertEqual([leaf.address for leaf in leaves], [(0,), (1, 0), (1, 1), (2,)])
        a, b = (tuple(map(Fr, row)) for row in (ANCHOR, FORM))
        low = tuple(x+y for x, y in zip(b, a))
        high = tuple(2*y-x for x, y in zip(b, a))
        zero = (Fr(0),)*4
        leaf = leaves[1]
        self.assertEqual([planes[k] for k, _, _ in leaf.cuts],
                         [(low, a), (high, a), (high, low), (zero, a), (zero, low), (zero, high)])
        self.assertTrue(all((l, r) == ((1, 0), (0, 1)) for _, l, r in leaf.cuts))
        cut_rows = [f'cut {j} 0\n' for j in range(6)]
        self.assertEqual(v.parse_cert(CERT + ''.join(cut_rows), leaf)[2], [0]*6)
        for rows in (cut_rows[:-1], cut_rows + ['cut 6 0\n']):
            with self.assertRaises(v.InvalidProof):
                v.parse_cert(CERT + ''.join(rows), leaf)

    def test_cover_including_zeros_and_both_global_signs(self):
        tree = slab(FORM, ['-1', '2'], [LEAF]*3)
        planes, leaves = v.parse_tree({'anchor': ANCHOR, 'tree': tree})
        for y, expected in [((1, 0, 0), [0, 2]), ((-1, 0, 0), [0, 2]),
                            ((-1, 1, 1), [0, 1, 2]), ((2, 1, 0), [1])]:
            for sign in (-1, 1):
                z = tuple(sign*x for x in (*y, -2*sum(y), *reversed(y)))

                def moment(f):
                    return sum(x*c for x, c in zip(z, f + f[-2::-1]))

                # At A=0 either orientation works, so both outer leaves
                # satisfy the products even when just one satisfies the forms.
                covered = [leaf.address[0] for leaf in leaves
                           if all(moment(planes[k][0])*moment(planes[k][1]) >= 0
                                  for k, _, _ in leaf.cuts)]
                self.assertEqual(expected, covered)

    def test_malformed_slab(self):
        doc = {'anchor': ANCHOR, 'tree': slab(FORM, ['-1', '2'], [LEAF]*3)}
        for key, bad in [('slopes', []), ('slopes', ['1', '2/2']), ('slopes', ['2', '1']),
                         ('slopes', [-1, '2']), ('form', FORM[:-1]), ('children', [LEAF]*2)]:
            with self.subTest(key=key, bad=bad), self.assertRaises(v.InvalidProof):
                broken = deepcopy(doc)
                broken['tree'][key] = bad
                v.parse_tree(broken)
        with self.assertRaises(v.InvalidProof):
            v.parse_tree({'anchor': ANCHOR, 'tree': dict(LEAF, N=8)})
        self.assertEqual(v.parse_tree({'anchor': ANCHOR, 'tree': LEAF})[1][0].cuts, ())

    def test_legacy_wedges_and_antipodal_path(self):
        doc = {'planes': [{'a': ANCHOR, 'b': FORM}],
               'tree': {'plane': 0, 'rays': [[1, 0], [0, 1]],
                        'children': [{'moments': [ANCHOR, FORM, ['0', '-1', '1', '0']],
                                      'children': [LEAF, LEAF]}, LEAF]}}
        _, leaves = v.parse_tree(doc)
        self.assertEqual([leaf.address for leaf in leaves], [(0, 0), (0, 1), (1,)])
        self.assertEqual([len(leaf.cuts) for leaf in leaves], [2, 2, 1])


class PSDTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tmp = tempfile.TemporaryDirectory()
        cls.addClassCleanup(tmp.cleanup)
        cls.root = Path(tmp.name)
        cls.exe = cls.root/'psd'
        cls.data = cls.root/'tables.txt'
        (cls.root/'psd.cpp').write_text(v.PSD_CPP)
        subprocess.run(['g++', '-O2', '-std=c++17', '-fopenmp', '-o', str(cls.exe),
                        str(cls.root/'psd.cpp')], check=True)

    def setUp(self):
        omp = patch.dict('os.environ', OMP_NUM_THREADS='1')
        omp.start()
        self.addCleanup(omp.stop)

    def test_signed_update_and_cancellation(self):
        a, b = tuple(map(Fr, (2, -1, 0))), tuple(map(Fr, (-1, 3, 0)))
        leaf = v.Leaf((), ((0, (1, 0), (0, 1)), (1, (1, 0), (0, 1))), '', 4, Fr(0))
        cuts, err = v.rank2_tables([(a, b), (tuple(-x for x in a), b)], leaf, [3, 3])
        base = ([0]*5, [0]*3, [v.S]*5)
        y = [4, 3]
        # Full z=(4,3,-14,3,4). Half its diagonal energy is 123;
        # the first cut subtracts half of 3*10*10, the product of its moments.
        self.assertEqual(v.quadratic_upper(y, 4, base, 1, cuts[:1], 0), -27*v.S)
        self.assertEqual(v.quadratic_upper(y, 4, base, 1, cuts, 0), 123*v.S)
        run = v.run_psd(self.exe, self.data, 4, base, 1, cuts[:1], -v.HEADROOM, 'witness')
        tag, *candidate = run.stdout.split()
        self.assertEqual(tag, 'NEGATIVE_CANDIDATE')
        self.assertLess(v.quadratic_upper(list(map(int, candidate)), 4, base, 1, cuts[:1],
                                          v.EVEN_ERROR+err), 0)
        v.replay(self.exe, self.data, 4, base, 1, cuts, v.EVEN_ERROR+err)

    def test_controls_on_actual_first_leaf(self):
        manifest = self.root/'proof.json'
        second = dict(LEAF, cert='second.txt')
        manifest.write_text(json.dumps({'anchor': ANCHOR, 'tree': slab(FORM, ['0'], [LEAF, second])}))
        (self.root/LEAF['cert']).write_text(CERT + 'cut 0 1/1000\n')
        (self.root/second['cert']).write_text(CERT + 'cut 0 0\n')
        receipt = v.verify(manifest, Fr(-100), True)
        self.assertEqual(receipt['missing_leaf_controls'], 'rejected')
        control = receipt['diagonal_control']
        self.assertEqual(control['path'], (0,))
        self.assertEqual(control['scale'], '0')
        self.assertLess(Fr(control['scaled_quadratic_upper']), 0)

        planes, (first, _) = v.parse_tree(json.loads(manifest.read_text()))
        omega, delta, lam = v.parse_cert((self.root/first.cert).read_text(), first)
        _, tables = v.continuum(first.N, omega, delta)
        cuts, err = v.rank2_tables(planes, first, lam)
        scaled = v.diagonal_control(self.exe, self.data, first, tables, delta, cuts, err,
                                    Fr(1, 1000))
        self.assertEqual(scaled['scale'], '1/1000')
        self.assertLess(Fr(scaled['scaled_quadratic_upper']), 0)


if __name__ == '__main__':
    unittest.main()
