#!/usr/bin/env python3
"""CLI regression tests for kmercamel bms and bms2unitigs; run after make kmercamel."""
import itertools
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


def parse_fasta(text):
    """Return the list of (header, sequence) of a FASTA file with one line per sequence."""
    lines = text.splitlines()
    assert len(lines) % 2 == 0 and all(line.startswith('>') for line in lines[::2]), text
    return [(header[1:], sequence) for header, sequence in zip(lines[::2], lines[1::2])]


class BMSTest(unittest.TestCase):
    def run_bms2unitigs(self, prefix, k, extra_args=()):
        return subprocess.run([str(BINARY), 'bms2unitigs', '-k', str(k), *extra_args, str(prefix)],
                              capture_output=True, text=True)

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
        # Also with the memory-efficient variant.
        variants = ([], ['-E'], ['--memory-efficient'])
        for k, sequences in cases:
            for complements, variant in itertools.product((False, True), variants):
                with self.subTest(k=k, sequences=sequences, complements=complements, variant=variant), \
                        tempfile.TemporaryDirectory() as directory:
                    directory = pathlib.Path(directory)
                    args = ['-A', *variant] + ([] if complements else ['-u'])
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

                    # bms2unitigs decodes the same unitigs, in the same order, with the abundances.
                    result = self.run_bms2unitigs(directory / 'unitigs', k, ['-A'])
                    self.assertEqual(result.returncode, 0, result.stderr)
                    self.assertEqual(parse_fasta((directory / 'unitigs.unitigs.fa').read_text()),
                                     [(f'{i} ka:f:{int(a) // 10}.{int(a) % 10}', s)
                                      for i, (a, s) in enumerate(zip(abundances, recovered))])
                    result = self.run_bms2unitigs(directory / 'unitigs', k)
                    self.assertEqual(result.returncode, 0, result.stderr)
                    self.assertEqual(parse_fasta((directory / 'unitigs.unitigs.fa').read_text()),
                                     [(str(i), s) for i, s in enumerate(recovered)])

                    # The superstring and mask are those of compute -S.
                    compute_args = [str(BINARY), 'compute', '-k', str(k), '-S', *variant] + ([] if complements else ['-u'])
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

    def test_memory_efficient_errors(self):
        with tempfile.TemporaryDirectory() as directory:
            directory = pathlib.Path(directory)
            fasta = directory / 'unitigs.fa'
            fasta.write_text('>0 ka:f:1.0\nACGT\n')
            # The variant uses a single thread, needs simplitigs or unitigs, and outputs only the min-one mask.
            for args, message in [
                (['bms', '-k', '3', '-E', '-t', '2'], 'single thread'),
                (['compute', '-k', '3', '-S', '-E', '-t', '2'], 'single thread'),
                (['compute', '-k', '3', '-E'], 'only for the input being simplitigs'),
                (['compute', '-k', '3', '-E', '-a', 'local-greedy'], 'only for the input being simplitigs'),
                (['compute', '-k', '3', '-S', '-E', '-M', str(directory / 'max.fa')], 'maskopt'),
            ]:
                with self.subTest(args=args):
                    result = subprocess.run([str(BINARY), *args, str(fasta)], capture_output=True, text=True)
                    self.assertNotEqual(result.returncode, 0)
                    self.assertIn(message, result.stderr)
            # An explicit single thread is fine.
            result = self.run_bms(directory, 3, ['ACGT'], ['-E', '-t', '1'])
            self.assertEqual(result.returncode, 0, result.stderr)
            # The input is checked in the same way.
            result = self.run_bms(directory, 3, ['ACNGT'], ['-E'])
            self.assertNotEqual(result.returncode, 0)
            self.assertIn('non-ACGT', result.stderr)
            result = self.run_bms(directory, 3, [], ['-E'])
            self.assertNotEqual(result.returncode, 0)
            self.assertIn('contains no sequences', result.stderr)
            fasta.write_text('>0\nAC\n')
            result = subprocess.run([str(BINARY), 'compute', '-k', '3', '-S', '-E', str(fasta)], capture_output=True, text=True)
            self.assertNotEqual(result.returncode, 0)
            self.assertIn('contains no k-mers', result.stderr)
            # Sequences are split at other characters than ACGT when computing a masked superstring.
            fasta.write_text('>0\nACGTNNGGTTNAC\n')
            result = subprocess.run([str(BINARY), 'compute', '-k', '4', '-S', '-E', '-u', str(fasta)], capture_output=True, text=True)
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertIn(result.stdout.splitlines()[1], ('AcgtGgtt', 'GgttAcgt'))

    def test_bms2unitigs_output_names(self):
        with tempfile.TemporaryDirectory() as directory:
            directory = pathlib.Path(directory)
            result = self.run_bms(directory, 3, ['TACG', 'GGC'], ['-A'], name='data.fasta')
            self.assertEqual(result.returncode, 0, result.stderr)
            result = self.run_bms2unitigs(directory / 'data', 3)
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertTrue((directory / 'data.unitigs.fa').exists())
            result = self.run_bms2unitigs(directory / 'data', 3, ['-A', '-o', str(directory / 'out.fa')])
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertEqual(sorted(s for _, s in parse_fasta((directory / 'out.fa').read_text())), ['GGC', 'TACG'])
            self.assertEqual(sorted(p.name for p in directory.iterdir()),
                             ['data.abundances', 'data.fasta', 'data.joins', 'data.mask', 'data.superstr',
                              'data.unitigs.fa', 'out.fa'])

    def test_bms2unitigs_errors(self):
        with tempfile.TemporaryDirectory() as directory:
            directory = pathlib.Path(directory)
            prefix = directory / 'unitigs'
            result = self.run_bms(directory, 3, ['TACG', 'GGC'])
            self.assertEqual(result.returncode, 0, result.stderr)
            # Missing abundances with -A; no output is created.
            result = self.run_bms2unitigs(prefix, 3, ['-A'])
            self.assertNotEqual(result.returncode, 0)
            self.assertIn('Cannot open input file', result.stderr)
            self.assertIn('unitigs.abundances', result.stderr)
            self.assertFalse((directory / 'unitigs.unitigs.fa').exists())
            # Missing archive.
            result = self.run_bms2unitigs(directory / 'missing', 3)
            self.assertNotEqual(result.returncode, 0)
            self.assertIn('Cannot open input file', result.stderr)
            # Wrong number of abundances.
            for abundances in ['10\n', '10\n20\n30\n']:
                (directory / 'unitigs.abundances').write_text(abundances)
                result = self.run_bms2unitigs(prefix, 3, ['-A'])
                self.assertNotEqual(result.returncode, 0)
                self.assertIn('abundances than unitigs', result.stderr)
            # Different lengths of the components.
            (directory / 'unitigs.joins').write_text('0\n')
            result = self.run_bms2unitigs(prefix, 3)
            self.assertNotEqual(result.returncode, 0)
            self.assertIn('different lengths', result.stderr)
            # Missing k and the unsupported -u.
            for args in [['bms2unitigs', str(prefix)], ['bms2unitigs', '-k', '3', '-u', str(prefix)]]:
                result = subprocess.run([str(BINARY), *args], capture_output=True, text=True)
                self.assertNotEqual(result.returncode, 0)

    def test_compute_has_no_alignment_option(self):
        result = subprocess.run([str(BINARY), 'compute', '-k', '3', '-S', '-A', 'x', 'unused.fa'], capture_output=True, text=True)
        self.assertNotEqual(result.returncode, 0)


if __name__ == '__main__':
    unittest.main()
