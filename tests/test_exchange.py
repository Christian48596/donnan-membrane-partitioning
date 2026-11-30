"""Independent equilibrium, capacity and inventory checks for Li/Na exchange."""
import sys
from pathlib import Path
import unittest
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'code'))
from hpm.exchange import (population_weight, populations, separation_factor,
                          ceiling, required_K, required_energy, solve_finite_bath)
from ion_specific import design_example_table


class IndependentSelectiveCapacity(unittest.TestCase):
    def test_capacity_dilution_and_endpoints(self):
        self.assertAlmostEqual(population_weight(.1,4.,2.),.4/6.)
        self.assertEqual(population_weight(0.,4.,0.),0.)
        self.assertEqual(population_weight(1.,4.,0.),1.)
        self.assertLess(population_weight(.5,4.,2.),population_weight(.5,4.,0.))

    def test_population_exchange_equilibrium(self):
        for y in [.001,.1,.5,.9]:
            for q in [.3,1.,3.]:
                f,x,p=populations(37.,y,.2,q=q,Gamma_f=.7)
                self.assertAlmostEqual((f/(1-f))/(y/(1-y)),q,11)
                self.assertAlmostEqual((x/(1-x))/(f/(1-f)),37*.7,10)
                self.assertAlmostEqual(p,.8*f+.2*x,14)
                self.assertAlmostEqual(separation_factor(37.,y,.2,q=q,Gamma_f=.7),
                                       (p/(1-p))/(y/(1-y)),10)

    def test_unselective_and_zero_capacity_limits(self):
        for y in [.01,.1,.5]:
            for w in [0.,.01,.5,1.]:
                self.assertAlmostEqual(separation_factor(1.,y,w,q=2.),2.,12)
            self.assertAlmostEqual(separation_factor(1e12,y,0.,q=.3),.3,12)
        self.assertIsNone(required_K(1.,.5,0.))  # no unique affinity at zero capacity

    def test_general_ceiling_and_small_selective_population(self):
        for y in [.01,.1,.5]:
            for w in [0.,.01,.1,.5]:
                for q in [.3,1.,3.]:
                    expected=q+w/(1-w)*(1-y+q*y)/y
                    self.assertAlmostEqual(ceiling(y,w,q=q),expected,11)
                    self.assertAlmostEqual(separation_factor(np.inf,y,w,q=q),expected,10)
        self.assertAlmostEqual(ceiling(.5,.1),1.2222222222222223)
        self.assertTrue(np.isinf(ceiling(.5,1.)))
        self.assertAlmostEqual(separation_factor(10.,.5,1.,q=2.,Gamma_f=.5),10.)

    def test_activity_ratio_path_preserves_selective_odds(self):
        # q*Gamma_f carries fixed transfer/external activity factors.
        selective=[]
        for gamma in [.5,1.,2.]:
            f,x,p=populations(100.,.01,.1,q=1/gamma,Gamma_f=gamma)
            selective.append(x)
        np.testing.assert_allclose(selective,100*.01/(.99+100*.01),rtol=1e-14)

    def test_target_inversion_and_known_energy(self):
        s=.6774193548387097
        for y in [.01,.1,.5]:
            for q in [.3,1.,3.]:
                for K in [.1,1.,10.,100.]:
                    target=separation_factor(K,y,s,q=q,Gamma_f=.7)
                    inferred=required_K(target,y,s,q=q,Gamma_f=.7)
                    self.assertAlmostEqual(inferred/K,1.,10)
        for alpha,energy in [(2.,-2.671),(3.,-4.692),(5.,-11.969)]:
            self.assertAlmostEqual(required_energy(alpha,.5,s),energy,3)
        self.assertIsNone(required_K(10.,.5,s))
        self.assertIsNone(required_K(ceiling(.5,s),.5,s))

    def test_broadcasting_and_pure_feed_limits(self):
        w=np.array([0.,.1,.5]);q=np.array([[.3],[1.],[3.]])
        values=separation_factor(100.,.01,w,q=q)
        self.assertEqual(values.shape,(3,3))
        for i in range(3):
            for j in range(3):
                self.assertAlmostEqual(values[i,j],separation_factor(100.,.01,w[j],q=q[i,0]))
        self.assertEqual(populations(np.inf,0.,.5),(0.,0.,0.))
        self.assertEqual(populations(np.inf,1.,.5),(1.,1.,1.))

    def test_invalid_physical_inputs(self):
        for kwargs in [dict(selective_fraction=-.1),dict(selective_fraction=1.1),
                       dict(selective_fraction=.1,coion_M=-1),dict(selective_fraction=.1,fixed_charge_M=0)]:
            with self.assertRaises(ValueError):population_weight(**kwargs)
        for call in [lambda:populations(-1,.1,.1),lambda:populations(1,.1,1.1),
                     lambda:populations(1,.1,.1,q=np.nan),
                     lambda:separation_factor(1,0,.1),
                     lambda:required_energy(2,.5,.5,temperature_K=-1)]:
            with self.assertRaises(ValueError):call()


class ConstructedReservoirTargets(unittest.TestCase):
    def test_mass_to_molar_conversion_and_independent_inverse(self):
        table=design_example_table()
        self.assertEqual(len(table),12)
        # Elemental masses: 0.100 g Li/L and 50.0 g Na/L, not salt masses.
        y=(.100/6.94)/(.100/6.94+50./22.98976928)
        self.assertAlmostEqual(y,.006581688123506533,15)
        np.testing.assert_allclose(table.y,y,rtol=0,atol=1e-15)
        np.testing.assert_array_equal(table.q,1.)
        np.testing.assert_array_equal(table.Gamma_f,1.)
        for row in table.itertuples():
            # Independently rearrange alpha-1=w(K-1)/[1+(1-w)y(K-1)].
            w=.1/(1+row.coion_to_fixed_charge)
            denominator=w-(row.target_alpha-1)*(1-w)*y
            self.assertEqual(row.finite_exchange_reachable,denominator>0)
            if denominator<=0:
                self.assertTrue(np.isnan(row.K_ex) and np.isnan(row.DeltaG_kJ_mol))
                self.assertEqual(row.status,'capacity_limit')
                continue
            expected=1+(row.target_alpha-1)/denominator
            self.assertAlmostEqual(row.K_ex/expected,1.,12)
            self.assertAlmostEqual(row.DeltaG_kJ_mol,
                -.00831446261815324*298.15*np.log(expected),11)
            self.assertAlmostEqual(separation_factor(row.K_ex,y,w),row.target_alpha,11)
        target10=table.loc[table.target_alpha==10].set_index('coion_to_fixed_charge')
        self.assertAlmostEqual(target10.loc[0.,'K_ex'],193.76767304795064,9)
        self.assertAlmostEqual(target10.loc[.5,'K_ex'],791.827356632008,9)
        self.assertFalse(target10.loc[1.,'finite_exchange_reachable'])
        self.assertAlmostEqual(target10.loc[0.,'target_membrane_Li_fraction'],.062136229671263844,14)

    def test_selective_population_reference_is_not_mixed_population_selectivity(self):
        # The selective site's Li/Na odds obey exchange directly; total uptake
        # also includes the free population unless w=1.
        y,q,gamma,K=.006581688123506533,.7,1.3,12.
        _,x,_=populations(K,y,.1,q=q,Gamma_f=gamma)
        selective_ratio=(x/(1-x))/(y/(1-y))
        self.assertAlmostEqual(selective_ratio,K*q*gamma,12)
        self.assertAlmostEqual(separation_factor(K,y,1.,q=q,Gamma_f=gamma),selective_ratio,12)
        self.assertLess(separation_factor(K,y,.1,q=q,Gamma_f=gamma),selective_ratio)


class FiniteBathInventory(unittest.TestCase):
    def test_sodium_preload_and_published_conditional_example(self):
        # Initially 1 mmol Li +99 mmol Na in bath, plus40 mmol membrane Na.
        result=solve_finite_bath(.001,.139,1.,.01,4.,0.,.1,100.)
        self.assertAlmostEqual(result['Li_bath_mol']+result['Li_membrane_mol'],.001,13)
        self.assertAlmostEqual(result['Na_bath_mol']+result['Na_membrane_mol'],.139,13)
        self.assertAlmostEqual(result['y_final'],.0021463880925956668,11)
        self.assertAlmostEqual(result['Li_membrane_mol'],.0007853611907506712,12)
        self.assertAlmostEqual(result['alpha'],9.310645696954031,9)
        self.assertAlmostEqual(result['bath_cations_M'],.1,13)

    def test_strong_exchange_cannot_exceed_lithium_inventory(self):
        result=solve_finite_bath(.001,.139,1.,.01,4.,0.,.1,1e12)
        self.assertLessEqual(result['Li_membrane_mol'],.001+1e-13)
        self.assertLessEqual(result['x'],.001/(.1*4*.01)+1e-11)
        self.assertLess(abs(result['Li_balance_error_mol']),1e-13)
        self.assertLess(abs(result['Na_balance_error_mol']),1e-13)
        with self.assertRaises(ValueError):solve_finite_bath(.001,.139,1.,.01,4.,0.,.1,np.inf)

    def test_zero_lithium_and_invalid_inventory(self):
        result=solve_finite_bath(0.,.14,1.,.01,4.,0.,.1,100.)
        self.assertEqual(result['Li_membrane_mol'],0.)
        self.assertEqual(result['Li_bath_mol'],0.)
        with self.assertRaises(ValueError):solve_finite_bath(.001,.001,1.,.01,4.,0.,.1,100.)


if __name__=='__main__':unittest.main()
