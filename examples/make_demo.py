"""Synthetic non-medical test data only; never use as experimental evidence."""
from pathlib import Path
import json, csv
from PIL import Image, ImageDraw

root=Path(__file__).parent/'demo_data'; root.mkdir(exist_ok=True)
images=[]
for i in range(4):
    p=root/f'placeholder_{i}.png'; im=Image.new('RGB',(800,600),(235,239,244)); d=ImageDraw.Draw(im)
    for j in range(8):
        x=55+j*90; y=80+(j*73+i*19)%370; d.ellipse((x,y,x+48+i*6,y+48+i*6),fill=(65+i*20,112+j*8,145))
    d.text((25,25),'SYNTHETIC PLACEHOLDER',fill='black'); im.save(p)
    images.append({'source':p.name,'raw':p.name,'label':f'Test {i+1}','processing':'none; synthetic placeholder','reuse':'demo only','quantification':'not applicable','pixel_um':.5,'scale_bar_um':50,'scale_color':'black'})
with (root/'values.csv').open('w',newline='') as f:
    w=csv.writer(f); w.writerow(['group','value','sd']); w.writerows([['Test 1',.3,.04],['Test 2',.5,.06],['Test 3',.6,.05],['Test 4',.8,.07]])
spec={'claim':'Synthetic demo of mixed image and quantitative panel layout; no experimental claim.','journal':'provisional research style','size_mm':[183,100],'dpi':600,'grid':[2,2],'panels':[{'id':'a','role':'demonstrate image grid','type':'image_grid','modality':'microscopy','cell':[0,0,2,1],'columns':2,'images':images},{'id':'b','role':'demonstrate bar plot','type':'bar','cell':[0,1,1,1],'source':'values.csv','x':'group','y':'value','error':'sd','ylabel':'Demo value','statistics':{'n':'synthetic, no actual samples','center':'illustrative','spread':'illustrative','test':'none'}},{'id':'c','role':'demonstrate dot plot','type':'dot','cell':[1,1,1,1],'source':'values.csv','x':'group','y':'value','error':'sd','ylabel':'Demo value','statistics':{'n':'synthetic','test':'none'}}]}
(root/'figure.json').write_text(json.dumps(spec,indent=2))
