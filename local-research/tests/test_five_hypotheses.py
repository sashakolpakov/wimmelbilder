import itertools
import math
import unittest
import numpy as np
from five_hypotheses.common import prime_table,window_primes
from five_hypotheses.segments import area,peak_stat
from five_hypotheses.two_clocks import build,wavelet_energy,sample_matched
from five_hypotheses.echo import forward,backward,echo_curve,matched_pairs
from five_hypotheses.diffusion import exact_word_return,walk,affine_word_walk,short_order_probe,TIMES
from five_hypotheses.bispectrum import datasets,transfer_dataset,signal_windows,bicoherence
from five_hypotheses.power_controls import perfect_power,cases


class FiveHypothesisTests(unittest.TestCase):
    def test_segment_sieve_and_gap_dependence(self):
        table=prime_table(200)
        self.assertEqual(list(window_primes(50,101)),list(np.flatnonzero(table[50:101])+50))
        self.assertTrue(np.allclose(area([2,4,6],1/30),area(np.array([2,4,6]),1/30)))
        self.assertTrue(np.array_equal(area([2,32,62],1/30),np.repeat(area([2],1/30),3)))
        self.assertEqual(peak_stat(np.ones(20)),0.0)
        rng=np.random.default_rng(42)
        alternating=np.tile([2,4],256)
        original=peak_stat(area(alternating,1/30))
        shuffled=[peak_stat(area(rng.permutation(alternating),1/30)) for _ in range(50)]
        self.assertGreater(original,max(shuffled))

    def test_mod30_transition_control_exactly_freezes_first_signal(self):
        primes=window_primes(10000,12000)
        gaps=np.diff(primes)
        labels=(primes[:-1]%30)*30+(primes[1:]%30)
        shuffled=gaps.copy();rng=np.random.default_rng(42)
        for label in np.unique(labels):
            idx=np.flatnonzero(labels==label)
            shuffled[idx]=rng.permutation(gaps[idx])
        np.testing.assert_array_equal(area(gaps,1/30),area(shuffled,1/30))

    def test_two_clock_groups_match_exact_counts(self):
        observed,baseline,groups,bins,scales=build(100000,108192)
        self.assertEqual(len(observed),8192)
        self.assertTrue(np.all(np.diff(bins)>=0))
        self.assertEqual(len(scales),4)
        for idx,k in groups:
            self.assertEqual(int(observed[idx].sum()),k)
            self.assertAlmostEqual(float(baseline[idx].sum()),k)
        rng=np.random.default_rng(42)
        for _ in range(3):
            surrogate=sample_matched(groups,len(observed),rng)
            for idx,k in groups:self.assertEqual(int(surrogate[idx].sum()),k)
            self.assertEqual(int(surrogate.sum()),int(observed.sum()))

    def test_wavelet_positive_control(self):
        scale=32
        t=np.arange(4096)
        sinusoid=np.cos(6*t/scale)
        self.assertGreater(wavelet_energy(sinusoid,scale),100*wavelet_energy(np.ones(len(t)),scale))

    def test_reversible_round_trip_and_matching(self):
        for a,b in itertools.product(range(32),repeat=2):
            self.assertEqual(backward(*forward(a,b,5),5),(a,b))
        self.assertEqual(len(echo_curve(101,8)),64)
        pairs=matched_pairs(12,40,303)
        seen=set()
        for p,c in pairs:
            self.assertEqual(p.bit_count(),c.bit_count())
            self.assertEqual(p%30,c%30)
            self.assertNotIn(p,seen);self.assertNotIn(c,seen)
            seen.update((p,c))

    def test_affine_word_exact_with_all_short_walks(self):
        for n in (15,21,49,143):
            inverse2=(n+1)//2
            for actions in itertools.product(range(4),repeat=4):
                brute=0
                for start in range(n):
                    x=start
                    for action in actions:
                        if action==0:x=(x+1)%n
                        elif action==1:x=(x-1)%n
                        elif action==2:x=(2*x)%n
                        else:x=(inverse2*x)%n
                    brute+=x==start
                exact,g=exact_word_return(n,actions)
                self.assertEqual(exact,brute,(n,actions))
                k=actions.count(2)-actions.count(3)
                self.assertEqual(g,math.gcd(pow(2,abs(k),n)-1,n) if k else n)
                if 1<g<n:
                    self.assertIn(g,{x['factor'] for x in short_order_probe(n,4)['proper_factors']})

    def test_short_order_probe_known_factor(self):
        result=short_order_probe(31*37,64)
        self.assertIn(31,{r['factor'] for r in result['proper_factors']})
        self.assertEqual(result['gcd_calls'],64)

    def test_walk_shapes_and_pairing(self):
        a=walk(77,1000,7); b=affine_word_walk(77,1000,7)
        self.assertEqual(len(a['counts']),len(TIMES))
        self.assertEqual(len(b['probabilities']),len(TIMES))
        self.assertTrue(all(0<=x<=1 for x in b['probabilities']))

    def test_return_estimators_against_exact_small_transition_matrix(self):
        n=15; inv2=(n+1)//2
        matrix=np.zeros((n,n))
        for x in range(n):
            for y in ((x+1)%n,(x-1)%n,(2*x)%n,(inv2*x)%n):
                matrix[x,y]+=0.25
        truth=float(np.trace(np.linalg.matrix_power(matrix,4))/n)
        direct=walk(n,50000,101)['counts'][0]/50000
        analytic=affine_word_walk(n,50000,202)['probabilities'][0]
        self.assertAlmostEqual(direct,truth,delta=0.01)
        self.assertAlmostEqual(analytic,truth,delta=0.01)

    def test_perfect_power_control(self):
        for n in (4,8,27,64,17**2,11**3,5**5):
            root,exponent=perfect_power(n)
            self.assertEqual(root**exponent,n)
        for n in (2,3,15,77,143,17*19):self.assertIsNone(perfect_power(n))
        examples=cases()
        self.assertIn(3,{item[-1] for item in examples})
        self.assertIn(5,{item[-1] for item in examples})
        for power,product,_,_,_,_ in examples:
            self.assertIsNotNone(perfect_power(power))
            self.assertIsNone(perfect_power(product))

    def test_bispectrum_factor_disjoint_and_bounded(self):
        train,test=datasets()
        all_values=[f for p,q,_ in train+test for f in (p,q)]
        self.assertEqual(len(all_values),len(set(all_values)))
        self.assertTrue(all((p*q).bit_length()==24 for p,q,_ in train+test))
        transfer=transfer_dataset(set(all_values))
        transfer_values=[f for p,q,_ in transfer for f in (p,q)]
        self.assertEqual(len(transfer_values),len(set(transfer_values)))
        self.assertTrue(set(all_values).isdisjoint(transfer_values))
        self.assertTrue(all((p*q).bit_length()==32 for p,q,_ in transfer))
        t=signal_windows(train[0][0]*train[0][1])
        b=bicoherence(t)
        self.assertEqual(len(b),36)
        self.assertTrue(np.all(b>=0) and np.all(b<=1+1e-12))
        phases=signal_windows(train[0][0]*train[0][1],encoding='unit-circle')
        self.assertEqual(phases.shape,t.shape)
        self.assertTrue(np.iscomplexobj(phases))
        b2=bicoherence(phases)
        self.assertTrue(np.all(b2>=0) and np.all(b2<=1+1e-12))

    def test_bicoherence_detects_synthetic_phase_coupling(self):
        rng=np.random.default_rng(99); width=64; windows=32; t=np.arange(width)
        phases=rng.uniform(-np.pi,np.pi,size=(2,windows))
        data=np.empty((3,windows,width))
        for j in range(windows):
            data[0,j]=np.cos(2*np.pi*2*t/width+phases[0,j])
            data[1,j]=np.cos(2*np.pi*3*t/width+phases[1,j])
            data[2,j]=np.cos(2*np.pi*5*t/width+phases[0,j]+phases[1,j])
        index=(2-1)*6+(3-1)
        self.assertGreater(bicoherence(np.fft.rfft(data,axis=2))[index],0.99)
        for j in range(windows):
            data[2,j]=np.cos(2*np.pi*5*t/width+rng.uniform(-np.pi,np.pi))
        self.assertLess(bicoherence(np.fft.rfft(data,axis=2))[index],0.5)


if __name__=='__main__':unittest.main()
