"""Regressions for complete QA, stale approvals and unverifiable alignment."""
import copy
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

from PIL import Image

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import medical as m

AUDITS=['audit_panel_alignment.py','validate_figure.py','audit_pdf_text.py',
        'audit_figure_collisions.py','audit_svg_schematic.py']


class TestFailureState(unittest.TestCase):
    def test_failed_calls_invalidate_old_qa(self):
        with tempfile.TemporaryDirectory() as td:
            root=Path(td); spec=root/'invalid.json'; out=root/'out'; out.mkdir()
            invalid_edge={'claim':'test','nodes':[{'id':'a','label':'A','column':0},
                           {'id':'b','label':'B','column':1}],'edges':[['b','a']]}
            cases=[(m.render,'{'),(m.schematic,'{'),(m.schematic,json.dumps(invalid_edge))]
            for call,content in cases:
                with self.subTest(call=call.__name__,content=content):
                    spec.write_text(content)
                    m.write_json(out/'qa.json',{'status':'REVIEW_REQUIRED'})
                    with self.assertRaises(ValueError): call(spec,out)
                    self.assertEqual(json.loads((out/'qa.json').read_text(encoding='utf-8'))['status'],'ERROR')
                    self.assertEqual(m.plt.get_fignums(),[])
            m.write_json(out/'qa.json',{'status':'REVIEW_REQUIRED'})
            with self.assertRaises(Exception): m.audit(root/'missing.pdf',Path(m.__file__),None,out)
            self.assertEqual(json.loads((out/'qa.json').read_text(encoding='utf-8'))['status'],'ERROR')

    def test_low_dpi_is_rejected(self):
        with tempfile.TemporaryDirectory() as td:
            fig=m.plt.figure()
            try:
                with self.assertRaisesRegex(ValueError,'DPI'): m.export(fig,Path(td),140)
            finally: m.plt.close(fig)

    def test_cache_invalidates_for_source_and_crop(self):
        with tempfile.TemporaryDirectory() as td:
            root=Path(td); src=root/'a.png'; cache=root/'cache'
            Image.new('RGB',(20,20),'red').save(src)
            _,hit=m.image_array(src,[0,0,10,10],cache); self.assertFalse(hit)
            _,hit=m.image_array(src,[0,0,10,10],cache); self.assertTrue(hit)
            arr,hit=m.image_array(src,[0,0,12,10],cache); self.assertFalse(hit); self.assertEqual(arr.shape,(10,12,3))
            Image.new('RGB',(20,20),'blue').save(src)
            arr,hit=m.image_array(src,[0,0,10,10],cache); self.assertFalse(hit); self.assertEqual(arr[0,0].tolist(),[0,0,255])


@unittest.skipUnless(all((m.VENDOR/n).is_file() for n in AUDITS),'Run scripts/bootstrap.py for real upstream integration tests')
class TestUpstreamQA(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp=tempfile.TemporaryDirectory(); cls.addClassCleanup(cls.tmp.cleanup)
        cls.root=Path(cls.tmp.name); cls.out=cls.root/'out'
        (cls.root/'v.csv').write_text('name,value\nA,0.2\nB,0.4\n')
        panels=[{'id':i,'role':'synthetic QA test','type':'bar','cell':[0,j,1,1],
                 'source':'v.csv','x':'name','y':'value','statistics':{'test':'none; synthetic'}} for j,i in enumerate(['a','b'])]
        cls.spec=cls.root/'figure.json'
        m.write_json(cls.spec,{'claim':'Synthetic QA fixture, not evidence','journal':'test','size_mm':[183,90],
                             'grid':[1,2],'panels':panels})
        cls.result=m.render(cls.spec,cls.out)

    def test_complete_render_and_export(self):
        self.assertEqual(self.result['status'],'REVIEW_REQUIRED')
        qa=json.loads((self.out/'qa.json').read_text(encoding='utf-8'))
        self.assertTrue(all(c['status']=='PASS' for c in qa['checks'].values()))
        for suffix in ['png','tiff']:
            with Image.open(self.out/('figure.'+suffix)) as im:
                self.assertAlmostEqual(im.info['dpi'][0],600,delta=.1)
                self.assertEqual(im.size,(4322,2125))
        with Image.open(self.out/'preview.png') as im:
            self.assertAlmostEqual(im.info['dpi'][0],140,delta=.1)
        report=json.loads((self.out/'alignment.json').read_text(encoding='utf-8'))
        self.assertEqual(report['pdf_sha256'],m.digest(self.out/'figure.pdf'))
        self.assertTrue(report['layout']['panels'])

    def test_missing_audits_block_render(self):
        with patch.object(m,'VENDOR',self.root/'missing-vendor'):
            result=m.render(self.spec,self.root/'blocked')
        self.assertEqual(result['status'],'BLOCKED')

    def test_status_only_and_malformed_alignment_are_blocked(self):
        pdf=self.out/'figure.pdf'; report=self.root/'bad-alignment.json'
        for data in [{'status':'PASS'},{'status':'NOT_APPLICABLE'},
                     {'status':'PASS','pdf_sha256':m.digest(pdf)},[],{'layout':[]}]:
            with self.subTest(data=data):
                m.write_json(report,data)
                self.assertEqual(m.audit_alignment(pdf,report)['status'],'BLOCKED')
        report.write_text('{')
        self.assertEqual(m.audit_alignment(pdf,report)['status'],'BLOCKED')

    def test_alignment_is_recomputed_and_bound_to_pdf(self):
        original=json.loads((self.out/'alignment.json').read_text(encoding='utf-8')); pdf=self.out/'figure.pdf'
        report=self.root/'changed-alignment.json'
        bad=copy.deepcopy(original); bad['pdf_sha256']='0'*64
        m.write_json(report,bad); self.assertEqual(m.audit_alignment(pdf,report)['status'],'BLOCKED')
        bad=copy.deepcopy(original); bad['layout']['panels'][1]['bbox_pt'][1]+=10
        m.write_json(report,bad); self.assertEqual(m.audit_alignment(pdf,report)['status'],'FAIL')
        bad=copy.deepcopy(original); bad['layout']['figure']['width_pt']+=10
        m.write_json(report,bad); self.assertEqual(m.audit_alignment(pdf,report)['status'],'BLOCKED')
        m.write_json(report,original); self.assertEqual(m.audit_alignment(pdf,report)['status'],'PASS')

    def test_schematic_svg_and_pdf_checks(self):
        result=m.schematic(m.ROOT/'examples/schematic.json',self.root/'schematic')
        self.assertEqual(result['status'],'REVIEW_REQUIRED')
        self.assertTrue(all(c['status']=='PASS' for c in result['checks'].values()))
        self.assertNotIn('<!DOCTYPE',(self.root/'schematic/figure.svg').read_text(encoding='utf-8'))

    def test_svg_adapter_preserves_dtd_rejection(self):
        svg=self.root/'untrusted.svg'; svg.write_text('<!DOCTYPE svg [<!ENTITY x "test">]><svg/>')
        logs=self.root/'svg-logs'; logs.mkdir()
        result=m.upstream('audit_svg_schematic.py',[svg,'--json'],logs)
        self.assertEqual(result['status'],'BLOCKED')
        self.assertIn('DTD or entity',Path(result['log']).read_text(encoding='utf-8'))


if __name__=='__main__': unittest.main()
