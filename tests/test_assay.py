import importlib.util,json,os,pathlib,subprocess,sys,tempfile,unittest,gzip
from unittest.mock import patch
ROOT=pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'scripts'))
import assay as A
import public_refs as R
def q(**kw): return dict({"task":"design","target":"BRAF V600E","assembly":"GRCh38"},**kw)
def fixture(name): return json.loads((ROOT/f'examples/{name}.json').read_text())
class Tests(unittest.TestCase):
    def test_catalog_full_backmap(self):
        for target,cache in A.load_cache().items():
            for build in ('GRCh38','GRCh37'):
                ref=R.resolve(q(target=target,assembly=build))
                self.assertIn(ref.seq[250],'AC')
                for pool in cache.values():
                    for row in pool['rows']:
                        a,b,c,d=A.binder(ref,row['f'],row['r'])
                        self.assertEqual(ref.seq[a-ref.base:b-ref.base+1],row['f'])
                        self.assertEqual(A.rc(ref.seq[c-ref.base:d-ref.base+1]),row['r'])
                        self.assertTrue(b<ref.start-10 and c>ref.end+10)
                        self.assertLessEqual(abs(row['tm_F_C']-row['tm_R_C']),2.001)
                        self.assertLessEqual(pool['bounds'][0],d-a+1)
                        self.assertLessEqual(d-a+1,pool['bounds'][1])
                        self.assertEqual(len(row['predicted_structures']),5)
    def test_default_names(self):
        for target in R.PANEL:
            for b in ('GRCh38','GRCh37'):
                x=A.run(q(target=target,assembly=b))
                self.assertTrue(x['pairs']);self.assertEqual(x['assembly'],b)
    def test_wrong_build_and_allele(self):
        for kw in ({'assembly':'?'},{'position':140753337},{'assembly':'GRCh37','position':140753336},{'reference_allele':'T'},{'chr':'chr8'}):
            with self.assertRaises(A.Invalid): A.run(q(**kw))
    def test_private_nonnuclear_unknown_reject(self):
        for kw in ({'target':'gene only'},{'mode':'cloning'},{'template':'bad'},{'sample':'private'},{'target':'new','chr':'chrM','start':10,'end':10}):
            with self.assertRaises(A.Invalid): A.run(q(**kw))
        with self.assertRaises(A.Invalid): A.run(fixture('reference-region'))
    def test_reach(self):
        p=A.run(fixture('sequencing'))['pairs'][0]
        self.assertEqual(p['product_bp'],145)
        self.assertTrue(p['reads']['target_in_retained_F'])
        self.assertFalse(p['reads']['target_in_retained_R'])
        self.assertFalse(A.run(q(mode='sequencing',read_bp=8,layout='PE'))['pairs'])
        self.assertFalse(A.read_plan((100,119,181,200),51,'PE',150,151)['target_in_retained_F'])
        self.assertTrue(A.read_plan((100,119,181,200),52,'PE',150,151)['target_in_retained_F'])
    def test_review_region_and_orientation(self):
        d=fixture('window-region-review')
        good=A.run(d)
        self.assertEqual(good['status'],'local_geometry_only')
        self.assertNotIn('tm_F_C',good['pairs'][0])
        self.assertFalse(A.run(dict(d,reverse=A.rc(d['reverse'])))['pairs'])
    def test_bounds(self):
        self.assertFalse(A.run(q(product_bp=[221,222]))['pairs'])
        with self.assertRaises(A.Invalid): A.run(q(product_bp=[120,80]))
        with self.assertRaises(A.Invalid): A.run(q(return_count=True))
    def test_bad_chromosome_file(self):
        with tempfile.TemporaryDirectory() as temp:
            p=pathlib.Path(temp)/'hg38';p.mkdir()
            (p/'chr17.fa.gz').write_bytes(gzip.compress(b'>chr17\nACGT\n'))
            with self.assertRaisesRegex(A.Invalid,'checksum mismatch'): A.run(fixture('reference-region'),temp)
    def test_wrong_packaged_manifests(self):
        with tempfile.TemporaryDirectory() as temp:
            p=pathlib.Path(temp)
            for f in ('catalog.json','ucsc-primary.json','BRAF-hg38.json'): (p/f).write_text('{}')
            with patch.object(A,'RES',p),patch.object(R,'RES',p):
                with self.assertRaises(A.Invalid): A.load_cache()
                with self.assertRaises(A.Invalid): R.manifest()
                with self.assertRaises((ValueError,KeyError)): R.record('hg38','BRAF-V600E')
    def test_all_offline_examples_cli(self):
        for f in sorted((ROOT/'examples').glob('*.json')):
            if f.name.startswith('reference-region'): continue
            r=subprocess.run([sys.executable,'-B',str(ROOT/'scripts/assay.py'),str(f)],capture_output=True)
            self.assertEqual(r.returncode,0,r.stderr)
            self.assertTrue(json.loads(r.stdout)['pairs'])
    @unittest.skipUnless(importlib.util.find_spec('primer3'),'optional live primer3')
    def test_catalog_reproduction(self):
        from reproduce_catalog import serialized
        self.assertEqual(serialized(),(R.RES/'catalog.json').read_bytes())
    @unittest.skipUnless(importlib.util.find_spec('primer3'),'optional live primer3')
    def test_custom_live_not_catalog(self):
        x=A.run(q(engine='primer3',product_bp=[225,255]))
        self.assertTrue(x['pairs'])
    @unittest.skipUnless(os.environ.get('AMPLICON_TEST_REFERENCE_DIR') and importlib.util.find_spec('primer3'),'optional official reference directory and primer3')
    def test_official_files_live_both_builds(self):
        for name,at in [('reference-region',7675500),('reference-region-grch37',7578818)]:
            f=ROOT/f'examples/{name}.json'
            r=subprocess.run([sys.executable,'-B',str(ROOT/'scripts/assay.py'),str(f),'--reference-dir',os.environ['AMPLICON_TEST_REFERENCE_DIR']],capture_output=True)
            self.assertEqual(r.returncode,0,r.stderr)
            d=json.loads(r.stdout);self.assertEqual(d['target_1based_inclusive'],[at,at+12])
            self.assertEqual(d['pairs'][0]['product_bp'],207)
            self.assertIn('MD5',d['source_check'])
if __name__=='__main__':unittest.main()
