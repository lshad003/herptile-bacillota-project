#!/usr/bin/env python3
# Unit tests for scripts/119_pyrg_thyx_check.py: translation, HMMER table parser and weak-hit rule.
# Output: printed report, exit status 1 if a test fails
"""Reads no project data and runs no search. The constants and functions are
taken from the script itself, so the tests cover the code that will run."""
import ast
import os
import random
import sys
import unittest

import numpy as np

SCRIPT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "119_pyrg_thyx_check.py")
NAMES = {"GENES", "CONTEXT", "PANEL", "ACC", "WORD", "MIN_PIECE", "WEAK_E", "MARGIN", "COVER", "code", "AMINO",
         "translate", "parse_domtbl", "best_domain", "is_weak", "residues", "judge"}


def load():
    with open(SCRIPT) as fh:
        tree = ast.parse(fh.read())
    keep = []
    for node in tree.body:
        if isinstance(node, ast.FunctionDef):
            names = {node.name}
        elif isinstance(node, ast.Assign):
            names = {n.id for n in node.targets if isinstance(n, ast.Name)}
        elif isinstance(node, ast.For):       # the loop that fills `code`
            names = {n.value.id for n in ast.walk(node) if isinstance(n, ast.Subscript)
                     and isinstance(n.ctx, ast.Store) and isinstance(n.value, ast.Name)}
        else:
            continue
        if names & NAMES and names <= NAMES:
            keep.append(node)
    space = {"np": np, "threshold": {"PF13500.12": "27.0 27.0"}}
    exec(compile(ast.Module(body=keep, type_ignores=[]), SCRIPT, "exec"), space)
    missing = NAMES - set(space)
    if missing:
        sys.exit("STOP: not found in the script: " + ", ".join(sorted(missing)))
    return space


S = load()

# A second translator that shares nothing with the script: plain strings and a
# codon table written out by amino acid (NCBI table 11).
TABLE = {c: a for a, codons in {
    "F": "TTT TTC", "L": "TTA TTG CTT CTC CTA CTG", "I": "ATT ATC ATA", "M": "ATG", "V": "GTT GTC GTA GTG",
    "S": "TCT TCC TCA TCG AGT AGC", "P": "CCT CCC CCA CCG", "T": "ACT ACC ACA ACG", "A": "GCT GCC GCA GCG",
    "Y": "TAT TAC", "*": "TAA TAG TGA", "H": "CAT CAC", "Q": "CAA CAG", "N": "AAT AAC", "K": "AAA AAG",
    "D": "GAT GAC", "E": "GAA GAG", "C": "TGT TGC", "W": "TGG", "R": "CGT CGC CGA CGG AGA AGG",
    "G": "GGT GGC GGA GGG"}.items() for c in codons.split()}
PAIR = {"A": "T", "T": "A", "G": "C", "C": "G"}

# A made-up 40-residue protein with all 20 amino acids, and its gene written by hand.
PROTEIN = "MACDEFGHIKLMNPQRSTVWYMKKLAEDRGHWCFYNQSTP"
GENE = ("ATG GCT TGC GAC GAA TTC GGT CAC ATC AAA CTG ATG AAC CCG CAG CGT TCT ACC GTT TGG "
        "TAC ATG AAG AAG TTA GCA GAG GAT AGA GGC CAT TGG TGT TTT TAT AAT CAA AGC ACT CCA").replace(" ", "")


def reverse_complement(s):
    return "".join(PAIR.get(b, "N") for b in reversed(s.upper()))


def plain_six_frames(seq):
    out = []
    for strand, s in (("+", seq.upper()), ("-", reverse_complement(seq))):
        for frame in range(3):
            aa = "".join(TABLE.get(s[i:i + 3], "X") for i in range(frame, len(s) - 2, 3))
            at = 0
            for piece in aa.split("*"):
                if len(piece) >= S["MIN_PIECE"]:
                    out.append(("%s%d" % (strand, frame + 1), at, piece, at == 0 or at + len(piece) == len(aa)))
                at += len(piece) + 1
    return sorted(out)


class Translation(unittest.TestCase):
    def test_complement_of_each_base(self):
        # AAA TTT CCC GGG read backwards on the other strand is CCC GGG AAA TTT = P G K F
        old, S["MIN_PIECE"] = S["MIN_PIECE"], 1
        try:
            got = {f: p for f, _, p, _ in S["translate"]("AAATTTCCCGGG") if f in ("+1", "-1")}
        finally:
            S["MIN_PIECE"] = old
        self.assertEqual(got, {"+1": "KFPG", "-1": "PGKF"})

    def test_known_gene_in_every_frame(self):
        self.assertEqual("".join(TABLE[GENE[i:i + 3]] for i in range(0, len(GENE), 3)), PROTEIN)
        for shift in range(3):
            # stops on both sides, so that the piece is exactly the protein
            forward = "C" * shift + "TAA" + GENE + "TAA" + "CC"
            for strand, seq in (("+", forward), ("-", reverse_complement(forward))):
                hits = [(f, p) for f, _, p, _ in S["translate"](seq) if p == PROTEIN]
                self.assertEqual(hits, [("%s%d" % (strand, shift + 1), PROTEIN)])

    def test_same_as_plain_translator(self):
        rng = random.Random(119)
        for k in range(200):
            seq = "".join(rng.choice("ACGTacgtNR" if k % 4 == 0 else "ACGT") for _ in range(rng.randint(2, 900)))
            self.assertEqual(sorted(S["translate"](seq)), plain_six_frames(seq))

    def test_contig_end(self):
        cut = {p: end for f, _, p, end in S["translate"](GENE + "TAA" + "CC") if f == "+1"}
        whole = {p: end for f, _, p, end in S["translate"]("TAA" + GENE + "TAA" + "CC") if f == "+1"}
        self.assertTrue(cut[PROTEIN])
        self.assertFalse(whole[PROTEIN])


# Lines written by HMMER 3.4 on made-up sequences. In 1457 neither the first
# domain nor the second carries the whole-sequence numbers.
SEARCH = """\
#                                                                            --- full sequence --- -------------- this domain -------------   hmm coord   ali coord   env coord
# target name        accession   tlen query name           accession   qlen   E-value  score  bias   #  of  c-Evalue  i-Evalue  score  bias  from    to  from    to  from    to  acc description of target
1457                 -            326 CTP_synth_N          PF06418.17   265   2.7e-09   42.4   1.9   1   2   0.00014      0.61   15.0   0.0     9    56    62   109    57   118 0.89 -
1457                 -            326 CTP_synth_N          PF06418.17   265   2.7e-09   42.4   1.9   2   2   8.5e-08   0.00036   25.5   1.5    87   152   204   269   181   273 0.83 -
"""
SCAN = """\
# target name        accession   tlen query name           accession   qlen   E-value  score  bias   #  of  c-Evalue  i-Evalue  score  bias  from    to  from    to  from    to  acc description of target
Adenylsucc_synt      PF00709.27   420 k_2_1                -            421    2e-194  652.0  24.9   1   1  2.2e-200  2.2e-194  651.8  24.9     1   420     2   421     2   421 1.00 Adenylosuccinate synthetase
"""


class Parser(unittest.TestCase):
    def test_sequence_and_domain_numbers_stay_apart(self):
        hits = S["parse_domtbl"](SEARCH.splitlines(True), "hmmsearch")
        self.assertEqual(list(hits), [("1457", "PF06418.17")])
        h = hits[("1457", "PF06418.17")]
        self.assertEqual((h["seq_evalue"], h["seq_score"]), (2.7e-09, 42.4))
        self.assertEqual([(d["evalue"], d["score"]) for d in h["domains"]], [(0.61, 15.0), (0.00036, 25.5)])
        d = S["best_domain"](h)
        self.assertEqual((d["model_from"], d["model_to"], d["seq_from"], d["seq_to"]), (87, 152, 204, 269))

    def test_hmmscan_columns(self):
        h = S["parse_domtbl"](SCAN.splitlines(True), "hmmscan")[("k_2_1", "PF00709.27")]
        self.assertEqual((h["name"], h["desc"]), ("Adenylsucc_synt", "Adenylosuccinate synthetase"))
        self.assertEqual((h["domains"][0]["seq_from"], h["domains"][0]["seq_to"]), (2, 421))

    def test_weak_by_either_number(self):
        def hit(whole, *domains):
            return dict(seq_evalue=whole, domains=[dict(evalue=e) for e in domains])
        self.assertTrue(S["is_weak"](hit(1e-5, 0.5, 0.2)))      # two poor domains, good together
        self.assertTrue(S["is_weak"](hit(0.5, 1e-5)))           # one good domain
        self.assertTrue(S["is_weak"](hit(1e-3, 1.0)))           # exactly at the limit
        self.assertFalse(S["is_weak"](hit(0.01, 0.01)))


def weak(score=30.0, a=11, b=110):
    return dict(acc="PF06418.17", domains=[dict(evalue=1e-5, score=score, seq_from=a, seq_to=b)])


def claim(score, a, b, acc="PF13500.12", desc="AAA domain"):
    return dict(acc=acc, name="AAA_26", desc=desc, domains=[dict(evalue=1e-20, score=score, seq_from=a, seq_to=b)])


class WeakHits(unittest.TestCase):
    def status(self, h, *claims):
        return S["judge"]("pyrG", h, list(claims))

    def test_no_competitor(self):
        self.assertEqual(self.status(weak()), ("UNRESOLVED TRACE", ""))

    def test_clear_relative_keeps_its_evidence(self):
        status, text = self.status(weak(), claim(90.0, 5, 120))
        self.assertEqual(status, "relative")
        for part in ("PF13500.12", "score 90.0", "E 1e-20", "threshold 27.0 27.0", "covers 100%", "5-120", "wins"):
            self.assertIn(part, text)

    def test_other_part_of_the_piece(self):
        self.assertEqual(self.status(weak(), claim(200.0, 150, 300)), ("UNRESOLVED TRACE", ""))

    def test_small_overlap(self):
        status, text = self.status(weak(), claim(200.0, 80, 300))     # 31 of 100 residues
        self.assertEqual(status, "UNRESOLVED TRACE")
        self.assertIn("covers 31%", text)
        self.assertIn("not decisive", text)

    def test_similar_score(self):
        self.assertEqual(self.status(weak(), claim(39.9, 5, 120))[0], "UNRESOLVED TRACE")
        self.assertEqual(self.status(weak(), claim(40.0, 5, 120))[0], "relative")

    def test_same_enzyme_or_same_model(self):
        same = claim(90.0, 5, 120, acc="PF99999.1", desc="CTP synthase, other domain")
        status, text = self.status(weak(), same)
        self.assertEqual(status, "UNRESOLVED TRACE")
        self.assertIn("same enzyme", text)
        self.assertEqual(self.status(weak(), claim(90.0, 5, 120, acc="PF06418.17")), ("UNRESOLVED TRACE", ""))

    def test_same_enzyme_blocks_another_winner(self):
        winner = claim(90.0, 5, 120, acc="PF13500.12")
        for acc in ("PF00001.1", "PF99999.1"):           # listed before and after the winner
            same = claim(25.0, 90, 130, acc=acc, desc="CTP synthase, other domain")
            for order in ((winner, same), (same, winner)):
                status, text = self.status(weak(), *order)
                self.assertEqual(status, "UNRESOLVED TRACE")
                self.assertIn("wins", text)
                self.assertIn("same enzyme", text)
        elsewhere = claim(90.0, 200, 300, acc="PF99999.1", desc="CTP synthase, other domain")
        self.assertEqual(self.status(weak(), winner, elsewhere)[0], "relative")   # no overlap, no say


if __name__ == "__main__":
    unittest.main(verbosity=2)
