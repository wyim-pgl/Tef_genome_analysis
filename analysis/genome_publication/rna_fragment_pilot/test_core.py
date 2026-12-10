import unittest
from core import *
class Tests(unittest.TestCase):
    def test_cigar(self):
        self.assertEqual(cigar_blocks(100,'5S10M2I5=3X4D6M20N4M2H'), ([(100,118),(122,128),(148,152)],[(128,148)],[(118,122)]))
    def test_no_skipped_coverage(self):
        b,n,d=cigar_blocks(0,'10M10N10M5D10M')
        self.assertFalse(overlap(b,[(10,20)]));self.assertFalse(overlap(b,[(30,35)]))
        self.assertTrue(overlap(b,[(35,36)]))
    def test_boundaries(self):
        self.assertFalse(overlap([(0,10)],[(10,20)]));self.assertTrue(overlap([(0,11)],[(10,20)]))
    def test_subtract(self):
        self.assertEqual(subtract([(0,20)],[(3,5),(8,25)]),[(0,3),(5,8)])
    def test_mate_union_dedup(self):
        a=parse_sam('q\t99\tchr\t1\t60\t10M\t=\t21\t30\tAAAAAAAAAA\t*\tNH:i:1\tHI:i:1')[1]
        b=parse_sam('q\t147\tchr\t21\t60\t10M\t=\t1\t-30\tAAAAAAAAAA\t*\tNH:i:1\tHI:i:1')[1]
        rs={a,b,a};self.assertEqual(len(rs),2);self.assertTrue(mate_found(a,rs))
        self.assertFalse(mate_found(a,{a}));self.assertEqual(union_records(rs),{'chr':[(0,10),(20,30)]})
        self.assertTrue(overlap(union_records(rs)['chr'],[(21,23)]))
    def test_mate_gap_not_coverage(self):
        self.assertFalse(overlap(merge([(0,10),(20,30)]),[(12,18)]))
    def test_nh_missing(self):
        self.assertEqual(parse_sam('q\t0\tchr\t1\t60\t1M\t*\t0\t0\tA\t*')[1][7],'missing')
    def test_bad_cigar(self):
        with self.assertRaises(AssertionError):cigar_blocks(0,'5M3Z')
if __name__=='__main__':unittest.main()
