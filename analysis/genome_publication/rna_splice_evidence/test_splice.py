import unittest
from splice import introns, discrepancies, parse_sj, target_key

class Tests(unittest.TestCase):
 def test_plus_partial(self):
  self.assertEqual(introns([(100,149),(200,249)]),[(150,199)])
  self.assertEqual(discrepancies([(100,149),(200,249)],[(90,149),(197,270)],[(197,199)]),[((150,199),'partial_boundary_shift',[(150,196)])])
 def test_minus_partial(self):
  self.assertEqual(discrepancies([(200,249),(100,149)],[(197,270),(90,149)],[(197,199)]),[((150,199),'partial_boundary_shift',[(150,196)])])
  self.assertEqual(target_key('HAP1_x',(150,199),'-'),('HAP1_x',150,199,2))
 def test_full_both_strands(self):
  for strand in ['+','-']:
   self.assertEqual(discrepancies([(100,149),(200,249)],[(90,270)],[(150,199)]),[((150,199),'fully_exon_covered_CDS_intron',[])])
   self.assertEqual(target_key('x',(150,199),strand)[3],1 if strand=='+' else 2)
 def test_merge_adjacent(self):
  self.assertEqual(introns([(1,10),(11,20),(30,40)]),[(21,29)])
 def test_duplicate_mapping_is_set(self):
  keys=[target_key('x',(10,20),'+')]*3
  self.assertEqual(len(set(keys)),1)
 def test_sj_columns(self):
  r=parse_sj('HAP1_x\t150\t199\t2\t2\t1\t7\t9\t31')
  self.assertEqual(r,('HAP1_x',150,199,2,2,1,7,9,31))
  self.assertEqual(parse_sj('x\t1\t2\t0\t0\t0\t0\t3\t9')[3],0)
 def test_invalid(self):
  for line in ['x\t1\t2','x\t2\t1\t1\t1\t0\t1\t0\t10','x\t1\t2\t3\t1\t0\t1\t0\t10']:
   with self.assertRaises(ValueError):parse_sj(line)

if __name__=='__main__':unittest.main()
