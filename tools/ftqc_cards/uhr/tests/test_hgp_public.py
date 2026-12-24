import unittest
from ftqc_cards.uhr.uhr_cards import load_uhr_code

class HgpPublicTests(unittest.TestCase):
    def test_public_loader(self):
        for name,n,k,positions in [('HGP450',15,32,{0,1,4}),('HGP882',21,50,{0,4,5})]:
            with self.subTest(name=name):
                c=load_uhr_code(name,joint_low_weight_basis=False)
                self.assertEqual((c['n'],c['k'],c['roster']['n'],c['roster']['k']), (2*n*n,k,2*n*n,k))
                self.assertEqual(c['roster']['family'], 'hgp')
                seeds=c['code'].meta['construction']['seed_inputs']['a']
                for i,row in enumerate(seeds):
                    self.assertEqual({j for j,v in enumerate(row) if v=='1'}, {(i+j)%n for j in positions})
                xs,zs=c['x_bars'],c['z_bars']
                self.assertEqual((len(xs),len(zs)),(k,k))
                self.assertTrue(all((x & h).bit_count()%2==0 for x in xs for h in c['hz']))
                self.assertTrue(all((z & h).bit_count()%2==0 for z in zs for h in c['hx']))
                self.assertTrue(all((x & z).bit_count()%2==(i==j) for i,x in enumerate(xs) for j,z in enumerate(zs)))
if __name__=='__main__': unittest.main()
