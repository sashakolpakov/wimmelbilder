import math
import unittest
from flint import fmpz_poly,nmod_poly
from relation_study.balanced_field import anchors,make_field,local_witnesses,rank2,verify_witness


class BalancedFieldStudyTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.n=101*113
        cls.anchor=anchors(cls.n)
        cls.field=make_field(cls.n,cls.anchor,100)

    def test_literal_source_identities(self):
        n=self.n; r=self.anchor; f=self.field
        self.assertEqual(f['exit'],'field')
        self.assertEqual(f['nodes'][0]+f['nodes'][3],f['nodes'][1]+f['nodes'][2])
        for u,h in r['private_roots'].items():self.assertEqual((r['v']*h*h-u)%n,0)
        F=fmpz_poly(f['F_coefficients']); A=fmpz_poly(f['A_coefficients']); B=fmpz_poly(f['B_coefficients'])
        self.assertEqual(F.degree(),13)
        self.assertEqual(int(F(0))%n,0)
        self.assertEqual(math.gcd(int(F.derivative()(0)),n),1)
        self.assertEqual([int(F(x)) for x in f['nodes']],f['verified_targets'])
        self.assertEqual(int(F.resultant(A)),f['inner']**4)
        self.assertEqual(int(F.resultant(B)),f['outer']**4)
        H=fmpz_poly(f['H_coefficients']); x=fmpz_poly([0,1]); M=f['M']
        difference=H-A*x**5
        self.assertTrue(all(int(c)%M==0 for c in difference.coeffs()))
        self.assertTrue(all(int(H[i])>=0 for i in range(1,8)))
        self.assertLess(int(H(n)),0)
        aux=f['aux_prime']; reduced=nmod_poly(f['F_coefficients'],aux)
        _,factors=reduced.factor()
        self.assertEqual(len(factors),1)
        self.assertEqual(factors[0][0].degree(),13)
        self.assertEqual(factors[0][1],1)

    def test_local_witnesses_independently(self):
        local=local_witnesses(self.field,1000)
        self.assertEqual(local['local_witness_rank'],2)
        nonzero=[]
        for w in local['witnesses']:
            p=w['prime']; root=w['root']; F=nmod_poly(self.field['F_coefficients'],p)
            self.assertEqual(F(root),0)
            self.assertEqual(F.gcd(F.derivative()).degree(),0)
            for key,coeffs,expected in (('A_residue',self.field['A_coefficients'],w['row'][0]),
                                        ('B_residue',self.field['B_coefficients'],w['row'][1])):
                x=int(nmod_poly(coeffs,p)(root)); self.assertEqual(x,w[key])
                self.assertIn(x,range(1,p))
                self.assertEqual(int(pow(x,(p-1)//2,p)==p-1),expected)
            nonzero.append(tuple(w['row']))
        self.assertEqual(rank2(nonzero),2)
        witness=local['witnesses'][0]
        self.assertTrue(verify_witness(self.field,witness))
        altered=dict(witness)
        altered['A_residue']=(altered['A_residue']+1)%altered['prime']
        self.assertFalse(verify_witness(self.field,altered))

    def test_rank_is_one_sided(self):
        self.assertEqual(rank2([(0,0)]),0)
        self.assertEqual(rank2([(1,0),(1,0)]),1)
        self.assertEqual(rank2([(1,0),(1,1)]),2)
        self.assertEqual(local_witnesses(self.field,3)['local_witness_rank'],0)


if __name__=='__main__':unittest.main()
