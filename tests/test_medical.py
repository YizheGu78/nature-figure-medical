import json, sys, tempfile, unittest
from pathlib import Path
from PIL import Image
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import medical as m

class TestMedical(unittest.TestCase):
    def test_inventory_and_cache(self):
        with tempfile.TemporaryDirectory() as td:
            root=Path(td); p=root/'a.png'; Image.new('RGB',(100,80),'red').save(p); (root/'b.png').write_bytes(p.read_bytes())
            report=m.inventory(root,root/'out'); self.assertEqual(report['images'],2)
            inv=json.loads((root/'out/inventory.json').read_text(encoding='utf-8')); self.assertEqual(inv['duplicate_candidates'][0]['kind'],'exact')
            a,hit=m.image_array(p,[0,0,40,30],root/'cache'); self.assertFalse(hit); self.assertEqual(a.shape,(30,40,3))
            _,hit=m.image_array(p,[0,0,40,30],root/'cache'); self.assertTrue(hit)
            with self.assertRaises(ValueError): m.image_array(p,[0,0,200,30],root/'cache')
    def test_render_and_block_missing_audits(self):
        with tempfile.TemporaryDirectory() as td:
            root=Path(td); (root/'v.csv').write_text('name,value\nA,0.2\nB,0.4\n')
            p=root/'f.json'; p.write_text(json.dumps({'claim':'synthetic','journal':'test','size_mm':[90,70],'dpi':300,'grid':[1,1],'panels':[{'id':'a','role':'test','type':'bar','cell':[0,0,1,1],'source':'v.csv','x':'name','y':'value','statistics':{'test':'none'}}]}))
            status=m.render(p,root/'out'); self.assertEqual(status['status'],'REVIEW_REQUIRED' if all((m.VENDOR/name).is_file() for name in ['validate_figure.py','audit_pdf_text.py','audit_figure_collisions.py','audit_panel_alignment.py']) else 'BLOCKED'); self.assertTrue(status['human_review_required']); self.assertTrue((root/'out/figure.pdf').is_file()); self.assertTrue((root/'out/figure.svg').is_file())
            if not m.VENDOR.exists(): self.assertEqual(status['status'],'BLOCKED')
    def test_invalid_scale(self):
        with self.assertRaises(ValueError): m.num('nan')

if __name__=='__main__': unittest.main()
