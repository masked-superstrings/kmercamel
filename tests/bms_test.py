#!/usr/bin/env python3
"""CLI regression tests for kmercamel bms; run after make kmercamel."""
import pathlib
import subprocess
import tempfile
import unittest

BINARY = pathlib.Path(__file__).resolve().parents[1] / 'kmercamel'


def reverse_complement(sequence):
    return sequence.translate(str.maketrans('ACGT', 'TGCA'))[::-1]


def canonical(sequence):
    return min(sequence, reverse_complement(sequence))


def decode(superstring, mask, joins, k):
    """Decode unitigs from BMS as in Note S6: split mask runs into simplitigs, then split them at joins."""
    unitigs = []
    start = None
    for i in range(len(superstring) + 1):
        active = i < len(superstring) and mask[i] == '1'
        if start is not None and (not active or joins[i] == '1'):
            unitigs.append(superstring[start:i + k - 1])
            start = None
        if active and start is None:
            start = i
    return unitigs


class BMSTest(unittest.TestCase):
    def run_bms(self, directory, k, sequences, extra_args=(), headers=None, name='unitigs.fa'):
        fasta = directory / name
        if headers is None:
            headers = [f'{i} ka:f:{i + 1.5}' for i in range(len(sequences))]
        fasta.write_text(''.join(f'>{h}\n{s}\n' for h, s in zip(headers, sequences)))
        return subprocess.run([str(BINARY), 'bms', '-k', str(k), *extra_args, str(fasta)], capture_output=True, text=True)

    def test_reconstruction(self):
        cases = [
            (3, ['TAC', 'ACG', 'GGC']),  # Full and shorter overlaps.
            (3, ['TACG']),              # No joins.
            (3, ['AAA', 'CCC']),        # Zero overlap.
            (3, ['TAC', 'ACG', 'CGG']), # Consecutive full overlaps.
            (4, ['ACAA', 'ATTT', 'AACA']),
            (1, ['A', 'C', 'G', 'T']),
            (31, ['A' * 31, 'A' * 30 + 'C']),
            (63, ['A' * 63, 'A' * 62 + 'C']),
            (127, ['A' * 127, 'A' * 126 + 'C']),
        ]
        for k, sequences in cases:
            for complements in (False, True):
                with self.subTest(k=k, sequences=sequences, complements=complements), tempfile.TemporaryDirectory() as directory:
                    directory = pathlib.Path(directory)
                    args = ['-A'] + ([] if complements else ['-u'])
                    result = self.run_bms(directory, k, sequences, args)
                    self.assertEqual(result.returncode, 0, result.stderr)
                    superstring, mask, joins = (
                        (directory / f'unitigs.{ext}').read_text().rstrip('\n') for ext in ('superstr', 'mask', 'joins'))
                    abundances = (directory / 'unitigs.abundances').read_text().split()
                    self.assertEqual(len(superstring), len(mask))
                    self.assertEqual(len(superstring), len(joins))
                    self.assertLessEqual(set(superstring), set('ACGT'))
                    self.assertLessEqual(set(mask), {'0', '1'})
                    self.assertLessEqual(set(joins), {'0', '1'})
                    # Joins only occur inside runs of ones in the mask.
                    self.assertTrue(all(mask[i] == '1' and i > 0 and mask[i - 1] == '1' for i, c in enumerate(joins) if c == '1'))

                    recovered = decode(superstring, mask, joins, k)
                    normalize = canonical if complements else (lambda s: s)
                    self.assertCountEqual(map(normalize, sequences), map(normalize, recovered))
                    # Abundances follow the order of the unitigs in the superstring
                    # (checkable only if no two input sequences are equal up to normalization).
                    expected = {normalize(s): str(round((i + 1.5) * 10)) for i, s in enumerate(sequences)}
                    self.assertEqual(len(abundances), len(sequences))
                    if len(expected) == len(sequences):
                        self.assertEqual([expected[normalize(s)] for s in recovered], abundances)

                    # The superstring and mask are those of compute -S.
                    compute_args = [str(BINARY), 'compute', '-k', str(k), '-S'] + ([] if complements else ['-u'])
                    ms = ''.join(subprocess.run(compute_args + [str(directory / 'unitigs.fa')], capture_output=True,
                                                text=True, check=True).stdout.splitlines()[1:])
                    self.assertEqual(ms.upper(), superstring)
                    self.assertEqual(''.join('1' if c.isupper() else '0' for c in ms), mask)

    def test_output_names(self):
        with tempfile.TemporaryDirectory() as directory:
            directory = pathlib.Path(directory)
            result = self.run_bms(directory, 3, ['ACGT'], name='data.fasta')
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertEqual(sorted(p.name for p in directory.iterdir()),
                             ['data.fasta', 'data.joins', 'data.mask', 'data.superstr'])
            result = self.run_bms(directory, 3, ['ACGT'], ['-A', '-o', str(directory / 'out')], name='data.fasta')
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertTrue((directory / 'out.abundances').exists())

    def test_abundance_tags(self):
        with tempfile.TemporaryDirectory() as directory:
            directory = pathlib.Path(directory)
            # BCALM-style km:f: is used when there is no ka:f:; ka:f: takes precedence.
            result = self.run_bms(directory, 3, ['AAAA', 'CCCC'], ['-A', '-u'],
                                  headers=['0 LN:i:4 KC:i:6 km:f:3.0', '1 km:f:1.0 ka:f:2.26'])
            self.assertEqual(result.returncode, 0, result.stderr)
            superstring = (directory / 'unitigs.superstr').read_text()
            abundances = (directory / 'unitigs.abundances').read_text().split()
            expected = ['30', '23'] if superstring.startswith('AAAA') else ['23', '30']
            self.assertEqual(abundances, expected)

    def test_errors(self):
        with tempfile.TemporaryDirectory() as directory:
            directory = pathlib.Path(directory)
            result = self.run_bms(directory, 3, ['ACGT'], ['-A'], headers=['0 LN:i:4'])
            self.assertNotEqual(result.returncode, 0)
            self.assertIn('no abundance tag', result.stderr)
            result = self.run_bms(directory, 5, ['ACGT'])
            self.assertNotEqual(result.returncode, 0)
            self.assertIn('shorter than k', result.stderr)
            result = self.run_bms(directory, 3, ['ACNGT'])
            self.assertNotEqual(result.returncode, 0)
            self.assertIn('non-ACGT', result.stderr)
            result = self.run_bms(directory, 3, ['ACGT'], ['-o', '/dev/null/out'])
            self.assertNotEqual(result.returncode, 0)
            self.assertIn('Cannot open output file', result.stderr)

    def test_compute_has_no_alignment_option(self):
        result = subprocess.run([str(BINARY), 'compute', '-k', '3', '-S', '-A', 'x', 'unused.fa'], capture_output=True, text=True)
        self.assertNotEqual(result.returncode, 0)


if __name__ == '__main__':
    unittest.main()
