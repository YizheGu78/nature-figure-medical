"""Local, deterministic biomedical figure composition and audit dispatcher."""
from __future__ import annotations
import argparse, ast, csv, hashlib, json, math, os, re, subprocess, sys
from pathlib import Path
from collections import defaultdict
from contextlib import contextmanager
from preview import save_preview
from bioinformatics import TYPES as BIO_TYPES, draw_panel as bioinformatics_panel
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
from matplotlib.transforms import ScaledTranslation
import numpy as np
from PIL import Image, ImageOps, ImageDraw

ROOT=Path(__file__).resolve().parents[1]
VENDOR=ROOT/'vendor'/'scripts'
PALETTE=['#426C8A','#D28A42','#438D83','#906FA1','#B85F65','#777777']
mpl.rcParams.update({'font.family':'sans-serif','font.sans-serif':['DejaVu Sans','Arial','Helvetica'], 'font.size':7,'axes.labelsize':7,'xtick.labelsize':6,'ytick.labelsize':6,'legend.fontsize':6,'svg.fonttype':'none','pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':0.7,'legend.frameon':False})


def require(condition, msg):
    if not condition: raise ValueError(msg)


def digest(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as f:
        for block in iter(lambda:f.read(1024*1024),b''): h.update(block)
    return h.hexdigest()


def write_json(path,value):
    Path(path).write_text(json.dumps(value,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')


def resolve(base,p):
    path=(base/str(p)).resolve(); require(path.is_file(),f'Missing input: {p}'); return path


def info(path):
    with Image.open(path) as im:
        thumb=ImageOps.grayscale(im).resize((9,8))
        a=np.asarray(thumb,dtype=np.int16); h=sum(int(v)<<i for i,v in enumerate((a[:,1:]>a[:,:-1]).ravel()))
        return {'path':str(path),'sha256':digest(path),'width':im.width,'height':im.height,'mode':im.mode,'format':im.format,'dhash':f'{h:016x}'}


def duplicates(records):
    result=[]
    for i,a in enumerate(records):
        for b in records[i+1:]:
            same=a['sha256']==b['sha256']
            distance=(int(a['dhash'],16)^int(b['dhash'],16)).bit_count()
            if same or distance<=4:
                result.append({'first':a['path'],'second':b['path'],'kind':'exact' if same else 'perceptual_candidate','hamming':distance})
    return result


def inventory(folder,out):
    out.mkdir(parents=True,exist_ok=True)
    paths=sorted(p for p in folder.rglob('*') if p.is_file() and p.suffix.lower() in {'.png','.jpg','.jpeg','.tif','.tiff','.bmp'} and not p.resolve().is_relative_to(out.resolve()))
    require(paths,'No supported images found')
    records=[info(p) for p in paths]; cols=4; w,h=250,205
    # One contact sheet per 48 files; never use preview for scientific inspection.
    sheets=[]
    for start in range(0,len(paths),48):
        part=paths[start:start+48]; sheet=Image.new('RGB',(cols*w,math.ceil(len(part)/cols)*h),'white'); draw=ImageDraw.Draw(sheet)
        for j,p in enumerate(part):
            with Image.open(p) as im:
                im=im.convert('RGB'); im.thumbnail((w-12,h-32))
                x=(j%cols)*w; y=(j//cols)*h
                sheet.paste(im,(x+(w-im.width)//2,y+5)); draw.text((x+5,y+h-25),f'{start+j+1:03d} {p.name[:28]}',fill='black')
        dst=out/f'contact-{start//48+1:02d}.png'; sheet.save(dst); sheets.append(str(dst))
    write_json(out/'inventory.json',{'images':records,'duplicate_candidates':duplicates(records)})
    return {'images':len(records),'contact_sheets':sheets,'report':str(out/'inventory.json')}


def rows(path):
    with path.open(newline='',encoding='utf-8-sig') as f:
        reader=csv.DictReader(f); headers=reader.fieldnames
        require(headers and all(headers) and len(set(headers))==len(headers),'CSV needs unique, nonempty column names')
        result=list(reader)
        require(all(None not in row and all(v is not None for v in row.values()) for row in result),'CSV row length differs from header')
        return result


def num(x):
    value=float(x); require(math.isfinite(value),'Nonfinite numeric value'); return value


def record_source(path, records):
    records.append({'path':str(path),'sha256':digest(path)})


def image_array(path, crop, cache):
    key=hashlib.sha256((digest(path)+json.dumps(crop)).encode()).hexdigest()
    dst=cache/(key+'.npy'); cache.mkdir(parents=True,exist_ok=True)
    if dst.exists(): return np.load(dst,allow_pickle=False),True
    with Image.open(path) as im:
        require(im.mode in {'L','RGB','RGBA'},f'{path.name}: use an explicitly processed 8-bit L/RGB/RGBA display image; retain raw source')
        if crop:
            require(len(crop)==4 and all(isinstance(v,int) for v in crop),'Crop must be integer [left,top,right,bottom]')
            l,t,r,b=crop; require(0<=l<r<=im.width and 0<=t<b<=im.height,'Crop outside source'); im=im.crop(crop)
        a=np.asarray(im).copy()
    np.save(dst,a,allow_pickle=False); return a,False


def image_panel(ax,p,base,cache,records,notes):
    images=p['images']; require(bool(images),'Empty image grid'); cols=int(p.get('columns',len(images))); require(cols>0,'Invalid columns')
    nrows=math.ceil(len(images)/cols); ax.set_axis_off(); ax.set_xlim(0,1); ax.set_ylim(0,1)
    width=ax.get_position().width*ax.figure.get_figwidth(); height=ax.get_position().height*ax.figure.get_figheight()
    cw=1/cols; ch=1/nrows
    for i,item in enumerate(images):
        src=resolve(base,item['source']); raw=resolve(base,item['raw']); processing=item.get('processing')
        require(isinstance(processing,str) and processing.strip(),'Document image processing (or none)')
        require('reuse' in item and 'quantification' in item,'Document reuse and quantification (or not applicable)')
        arr,hit=image_array(src,item.get('crop'),cache); H,W=arr.shape[:2]
        # Fit without distorting or silently cropping, accounting for physical axes ratio.
        tw=cw*.96; th=ch*.82
        if W/H > tw*width/(th*height): th=tw*width*H/(W*height)
        else: tw=th*height*W/(H*width)
        x=(i%cols)*cw+(cw-tw)/2; y=1-(i//cols+1)*ch+(ch*.86-th)/2
        ax.imshow(arr,extent=(x,x+tw,y,y+th),aspect='auto',interpolation='none',cmap='gray',vmin=0,vmax=255)
        ax.text((i%cols+.5)*cw,y+th+min(.025,ch*.05),str(item.get('label','')),ha='center',va='bottom',fontsize=6)
        metadata=info(src); metadata.update({'panel':p['id'],'raw':str(raw),'raw_sha256':digest(raw),'crop':item.get('crop'),'processing':processing,'reuse':item['reuse'],'quantification':item['quantification'],'pixel_um':item.get('pixel_um'),'scale_bar_um':item.get('scale_bar_um'),'cache_hit':hit,'effective_ppi':round(min(W/(tw*width),H/(th*height)),1)})
        records.append(metadata)
        if metadata['effective_ppi']<300: notes.append(f"{p['id']}/{src.name}: effective resolution <300 ppi")
        if p.get('modality') in {'histology','microscopy','fluorescence'} or 'scale_bar_um' in item:
            pixel=num(item['pixel_um']); length=num(item['scale_bar_um']); require(pixel>0 and length>0,'Scale must be positive'); fraction=length/pixel/W; require(0<fraction<=.65,'Scale bar exceeds usable image width')
            bx=x+tw*.92; by=y+th*.1; color=item.get('scale_color','white'); require(color in {'white','black'},'Scale color must be black or white')
            ax.plot([bx-tw*fraction,bx],[by,by],color=color,lw=1.5,solid_capstyle='butt'); ax.text(bx-tw*fraction/2,by+th*.035,f'{length:g} µm',color=color,ha='center',va='bottom',fontsize=5.5)


def plot_panel(ax,p,base,records):
    path=resolve(base,p['source']); record_source(path,records); data=rows(path); require(bool(data),'CSV is empty')
    require(isinstance(p.get('statistics'),dict) and p['statistics'],'Provide statistics/provenance metadata')
    t=p['type']; x=p.get('x','x'); y=p.get('y','y')
    if t in BIO_TYPES:
        details=bioinformatics_panel(ax,p,data)
        records[-1].update({'panel':p['id'],'type':t,'details':details})
        return details
    if t in {'bar','dot'}:
        labels=[r[x] for r in data]; vals=[num(r[y]) for r in data]; require(len(set(labels))==len(labels),'Duplicate category in bar/dot; aggregate externally with documented statistics')
        pos=np.arange(len(vals)); colors=[PALETTE[0] if v!=p.get('highlight') else PALETTE[1] for v in labels]
        err=[num(r[p['error']]) for r in data] if p.get('error') else None
        if err is not None: require(all(v>=0 for v in err),'Negative uncertainty')
        if t=='bar': ax.bar(pos,vals,yerr=err,color=colors,width=.65,capsize=2)
        else: ax.errorbar(pos,vals,yerr=err,fmt='o',color=PALETTE[0],capsize=2)
        ax.set_xticks(pos,labels,rotation=p.get('rotation',0),rotation_mode='anchor',ha='right' if p.get('rotation',0) else 'center')
    elif t in {'line','scatter'}:
        grouped=defaultdict(list)
        for r in data: grouped[r[p['group']] if p.get('group') else ''].append((num(r[x]),num(r[y])))
        for i,(label,xy) in enumerate(grouped.items()):
            if t=='line': xy=sorted(xy); ax.plot(*zip(*xy),label=label,color=PALETTE[i%len(PALETTE)],marker='o',ms=2)
            else: ax.scatter(*zip(*xy),label=label,color=PALETTE[i%len(PALETTE)],s=9)
        if p.get('group'): ax.legend(loc='best')
    elif t=='heatmap':
        xlabels=list(dict.fromkeys(r[x] for r in data)); ylabels=list(dict.fromkeys(r[y] for r in data)); mat=np.full((len(ylabels),len(xlabels)),np.nan)
        for r in data:
            i,j=ylabels.index(r[y]),xlabels.index(r[x]); require(np.isnan(mat[i,j]),'Duplicate heatmap cell'); mat[i,j]=num(r[p.get('value','value')])
        require(np.isfinite(mat).all(),'Missing heatmap cell'); im=ax.imshow(mat,aspect='auto',cmap=p.get('cmap','viridis'),interpolation='none')
        ax.set_xticks(range(len(xlabels)),xlabels,rotation=45,rotation_mode='anchor',ha='right'); ax.set_yticks(range(len(ylabels)),ylabels)
        # Color scale is an inset, not a comparable plot panel.
        cax=ax.inset_axes([1.04,0,.045,1]); ax.figure.colorbar(im,cax=cax,label=p.get('color_label',''))
    else: raise ValueError('Unsupported panel type: '+t)
    ax.set_xlabel(p.get('xlabel','')); ax.set_ylabel(p.get('ylabel',''))
    if p.get('ylim'): ax.set_ylim(*p['ylim'])
    if p.get('title'): ax.set_title(p['title'],fontsize=7)


def upstream(name,args,logs):
    script=VENDOR/name
    if not script.exists(): return {'status':'BLOCKED','reason':'Run scripts/bootstrap.py'}
    try:
        runner=ROOT/'scripts'/'audit_svg_compat.py' if name=='audit_svg_schematic.py' else script
        child_env={**os.environ,'PYTHONUTF8':'1'}
        p=subprocess.run([sys.executable,'-X','utf8',str(runner),*map(str,args)],capture_output=True,text=True,encoding='utf-8',timeout=120,env=child_env)
        (logs/(name+'.log')).write_text(p.stdout+'\n'+p.stderr,encoding='utf-8'); return {'status':{0:'PASS',1:'FAIL',2:'BLOCKED'}.get(p.returncode,'BLOCKED'),'exit':p.returncode,'log':str(logs/(name+'.log'))}
    except (OSError,subprocess.TimeoutExpired) as e: return {'status':'BLOCKED','reason':str(e)}


def local_pdf(pdf):
    import pymupdf as fitz
    bad=[]
    with fitz.open(pdf) as doc:
        for page in doc:
            for block in page.get_text('dict',flags=fitz.TEXTFLAGS_TEXT)['blocks']:
                for line in block.get('lines',[]):
                    for span in line['spans']:
                        if span['size']<4.99: bad.append({'text':span['text'],'size':span['size']})
    return {'status':'FAIL' if bad else 'PASS','small_text':bad}


def audit(pdf,source,alignment,out):
    with qa_run(out):
        out.mkdir(parents=True,exist_ok=True); logs=out/'qa-logs'; logs.mkdir(exist_ok=True)
        checks={'local_font':local_pdf(pdf),'upstream_source':upstream('validate_figure.py',[source,'--json'],logs),'upstream_font':upstream('audit_pdf_text.py',[pdf,'--json'],logs),'upstream_collision':upstream('audit_figure_collisions.py',[pdf,'--strict','--json'],logs)}
        checks['alignment']=audit_alignment(pdf,alignment)
        status=qa_status(checks)
        result={'status':status,'checks':checks,'pdf_sha256':digest(pdf),'source_sha256':digest(source),'human_review_required':True}
        write_json(out/'qa.json',result); return result


def qa_status(checks):
    return 'FAIL' if any(x['status']=='FAIL' for x in checks.values()) else 'BLOCKED' if any(x['status'] not in {'PASS','NOT_APPLICABLE'} for x in checks.values()) else 'REVIEW_REQUIRED'


@contextmanager
def qa_run(out):
    out.mkdir(parents=True,exist_ok=True)
    write_json(out/'qa.json',{'status':'BLOCKED','reason':'Run in progress or interrupted; previous approval invalid','human_review_required':True})
    try:
        yield
    except Exception as exc:
        write_json(out/'qa.json',{'status':'ERROR','reason':str(exc),'human_review_required':True})
        raise


def audit_alignment(pdf,alignment):
    try:
        require(alignment is not None,'No current rendered alignment report')
        ar=json.loads(alignment.read_text(encoding='utf-8'))
        require(isinstance(ar,dict) and ar.get('pdf_sha256')==digest(pdf),'Alignment report does not match current PDF')
        require(isinstance(ar.get('layout'),dict),'No measured alignment layout')
        require((VENDOR/'audit_panel_alignment.py').is_file(),'Run scripts/bootstrap.py')
        sys.path.insert(0,str(VENDOR))
        from audit_panel_alignment import audit_layout_manifest, exit_code
        report=audit_layout_manifest(ar['layout'],tolerance_pt=1.5,gutter_tolerance_pt=1.5,require_panel_labels=True)
        state={0:'PASS',1:'FAIL',2:'BLOCKED'}[exit_code(report,strict=True)]
        if report.get('verdict')=='NOT APPLICABLE': state='NOT_APPLICABLE'
        if state in {'PASS','NOT_APPLICABLE'}:
            import pymupdf as fitz
            with fitz.open(pdf) as doc:
                require(len(doc)==1,'Expected a single-page figure PDF')
                size=ar['layout']['figure']
                require(abs(doc[0].rect.width-size['width_pt'])<0.1 and abs(doc[0].rect.height-size['height_pt'])<0.1,'Alignment canvas differs from PDF')
        return {'status':state,'report':str(alignment),'verdict':report['verdict'],'summary':report['summary']}
    except (ValueError,KeyError,TypeError,OSError,AttributeError) as exc:
        return {'status':'BLOCKED','reason':str(exc)}


def export(fig,out,dpi):
    require(dpi>=300,'DPI must be >=300')
    fig.savefig(out/'figure.pdf',dpi=dpi); fig.savefig(out/'figure.svg',dpi=dpi)
    # Only our generated SVG is normalized; untrusted SVG DTDs remain rejected.
    svg=out/'figure.svg'
    svg.write_text(re.sub(r'<!DOCTYPE[^>]*>\s*','',svg.read_text(encoding='utf-8'),count=1),encoding='utf-8')
    fig.savefig(out/'figure.tiff',dpi=dpi,pil_kwargs={'compression':'tiff_lzw'}); fig.savefig(out/'figure.png',dpi=dpi)
    for suffix in ['png','tiff']:
        with Image.open(out/('figure.'+suffix)) as im:
            require(min(im.info.get('dpi',(0,0)))>=299.9,'Exported raster DPI below 300')
            expected=fig.get_size_inches()*dpi
            require(all(abs(actual-wanted)<=1 for actual,wanted in zip(im.size,expected)),'Exported raster dimensions differ from requested size')
    save_preview(fig,out/'preview.png')


def source_audit_bundle(source,out):
    """Inspection snapshot of executed custom code and its real exporter modules.

    Source preflight must see the delegated font/export implementation rather
    than declaring missing settings just because the user script calls a helper.
    This snapshot is never executed; originals and their hashes remain intact.
    """
    # Preview generation is navigation-only, not a submission raster export.
    # Its module hash is retained separately; export() verifies the actual
    # submission PNG/TIFF DPI and pixel dimensions regardless of source lint.
    paths=list(dict.fromkeys([source,ROOT/'scripts'/'medical.py']))
    parts=['"""Static inspection snapshot only; not an executable entry point."""\nfrom __future__ import annotations\n']
    hashes={}
    for path in paths:
        content=path.read_text(encoding='utf-8'); tree=ast.parse(content)
        lines=content.splitlines(keepends=True)
        for node in tree.body:
            if isinstance(node,ast.ImportFrom) and node.module=='__future__':
                for i in range(node.lineno-1,node.end_lineno): lines[i]='\n'
        parts.append('\n# Source: '+str(path)+'\n'+''.join(lines)+'\n')
        hashes[str(path)]=digest(path)
    bundle=out/'source-audit.py'; bundle.write_text(''.join(parts),encoding='utf-8')
    return bundle,hashes


def export_custom(fig, *, axes, panel_ids, source, out, provenance, dpi=600, exemptions=None):
    """Export and audit a prompt-authored figure with measured layout and sources.

    The caller supplies real input files and scientific metadata, not a stored
    QA verdict. This helper adds panel letters; do not add duplicate letters.
    The figure is closed after export, including on failure.
    """
    out=Path(out); source=Path(source).resolve(); axes=list(axes); panel_ids=list(panel_ids)
    with qa_run(out):
        try:
            require(source.is_file(),'Custom figure source script is required')
            require(isinstance(provenance,dict) and provenance.get('claim') and provenance.get('journal')
                    and provenance.get('statistics'),'Custom figure needs claim, journal and statistics/provenance metadata')
            paths=provenance.get('sources')
            require(isinstance(paths,list) and paths,'Custom figure must list its input source files')
            inputs=[]
            for path in paths:
                path=Path(path).resolve(); require(path.is_file(),f'Missing custom source: {path}')
                inputs.append({'path':str(path),'sha256':digest(path)})
            require(axes and len(axes)==len(panel_ids) and len(set(panel_ids))==len(panel_ids),
                    'Custom axes and unique panel_ids must match')
            require(all(re.fullmatch('[a-z]+',ident) for ident in panel_ids),'Panel ids must be lowercase letters')
            for ax,ident in zip(axes,panel_ids):
                require(ax.figure is fig,'All custom axes must belong to the supplied figure')
                ax.set_gid(ident)
                ax.text(0,1,ident,transform=ax.transAxes+ScaledTranslation(-9/72,5/72,fig.dpi_scale_trans),
                        fontsize=8,fontweight='bold',ha='left',va='bottom')
            fig.canvas.draw(); alignment=out/'alignment.json'
            if (VENDOR/'audit_panel_alignment.py').is_file():
                sys.path.insert(0,str(VENDOR))
                from audit_panel_alignment import matplotlib_layout_manifest
                report={'layout':matplotlib_layout_manifest(fig,axes=axes,panel_ids=panel_ids,exemptions=exemptions or [])}
            else: report={'status':'BLOCKED','reason':'Install pinned upstream alignment auditor'}
            export(fig,out,int(dpi)); report['pdf_sha256']=digest(out/'figure.pdf'); write_json(alignment,report)
            saved={**provenance,'sources':inputs,'mode':'prompt-authored custom Python',
                   'source_script':str(source),'source_sha256':digest(source)}
            write_json(out/'provenance.json',saved)
            bundle,hashes=source_audit_bundle(source,out)
            result=audit(out/'figure.pdf',bundle,alignment,out)
            result['custom_source_sha256']=digest(source); result['audited_source_files']=hashes
            result['renderer_modules']={name:digest(ROOT/'scripts'/name) for name in ['medical.py','bioinformatics.py','preview.py']}
            write_json(out/'qa.json',result)
            return result
        finally:
            plt.close(fig)


def render(spec_path,out):
    with qa_run(out):
        spec=json.loads(spec_path.read_text(encoding='utf-8')); base=spec_path.parent
        require(spec.get('claim') and spec.get('journal'),'Claim and target journal/profile required'); panels=spec['panels']; require(len(panels)>0,'Empty figure')
        width,height=map(num,spec.get('size_mm',[183,130])); require(width>0 and height>0,'Invalid size'); dpi=int(spec.get('dpi',600)); require(dpi>=300,'DPI must be >=300')
        nr,nc=map(int,spec['grid']); require(nr>0 and nc>0,'Invalid grid'); used=set(); ids=set(); records=[]; sources=[]; notes=[]; axes=[]
        has_bio=any(p.get('type') in BIO_TYPES for p in panels)
        margins={'left':.20 if has_bio else .11,'right':.78 if has_bio else .89,
                 'top':.88 if has_bio else .9,'bottom':(.30 if any(p.get('type')=='upset' for p in panels) else .18) if has_bio else .12,
                 **spec.get('margins',{})}
        require(0<=margins['left']<margins['right']<=1 and 0<=margins['bottom']<margins['top']<=1,'Invalid figure margins')
        fig=plt.figure(figsize=(width/25.4,height/25.4)); gs=fig.add_gridspec(nr,nc,**margins,wspace=spec.get('wspace',.55),hspace=spec.get('hspace',.6))
        if spec.get('figure_note'): fig.text(.5,.975,spec['figure_note'],ha='center',va='top',fontsize=6)
        try:
            for p in panels:
                ident=p['id']; require(re.fullmatch('[a-z]+',ident) and ident not in ids,'Unique lowercase panel id required'); ids.add(ident); require(p.get('role'),'Panel evidence role required')
                r,c,rs,cs=map(int,p['cell']); require(0<=r<nr and 0<=c<nc and rs>0 and cs>0 and r+rs<=nr and c+cs<=nc,'Invalid cell'); cells={(i,j) for i in range(r,r+rs) for j in range(c,c+cs)}; require(not used&cells,'Overlapping grid cells'); used|=cells
                ax=fig.add_subplot(gs[r:r+rs,c:c+cs]); ax.set_gid(ident); axes.append(ax)
                if p['type']=='image_grid': image_panel(ax,p,base,out/'.medfig-cache',records,notes)
                else:
                    details=plot_panel(ax,p,base,sources)
                    if details: notes.extend(f"{ident}: {warning}" for warning in details.get('warnings',[]))
                ax.text(0,1,ident,transform=ax.transAxes+ScaledTranslation(-9/72,5/72,fig.dpi_scale_trans),fontsize=8,fontweight='bold',ha='left',va='bottom')
            fig.canvas.draw(); alignment=out/'alignment.json'
            alignment.unlink(missing_ok=True)
            if (VENDOR/'audit_panel_alignment.py').is_file():
                sys.path.insert(0,str(VENDOR))
                from audit_panel_alignment import require_matplotlib_panel_alignment, matplotlib_layout_manifest, PanelAlignmentError
                try:
                    require_matplotlib_panel_alignment(fig,axes=axes,panel_ids=[a.get_gid() for a in axes],json_out=alignment,tolerance_pt=1.5,gutter_tolerance_pt=1.5,require_panel_labels=True,strict=True,exemptions=spec.get('alignment_exemptions',[]))
                except PanelAlignmentError:
                    notes.append('Alignment failed; draft only')
                report=json.loads(alignment.read_text(encoding='utf-8'))
                if 'layout' not in report:
                    report['layout']=matplotlib_layout_manifest(fig,axes=axes,panel_ids=[a.get_gid() for a in axes],exemptions=spec.get('alignment_exemptions',[]))
            else: report={'status':'BLOCKED','reason':'Install pinned upstream alignment auditor'}
            export(fig,out,dpi)
            report['pdf_sha256']=digest(out/'figure.pdf'); write_json(alignment,report)
        finally: plt.close(fig)
        dups=duplicates(records); write_json(out/'provenance.json',{'spec_sha256':digest(spec_path),'images':records,'quantitative_sources':sources,'duplicate_candidates':dups,'notes':notes,'claim':spec['claim'],'journal':spec['journal'],'panel_roles':{p['id']:p['role'] for p in panels},'statistics':{p['id']:p.get('statistics') for p in panels if p['type']!='image_grid'}})
        q=audit(out/'figure.pdf',Path(__file__),alignment,out); q['spec_sha256']=digest(spec_path)
        q['renderer_modules']={name:digest(ROOT/'scripts'/name) for name in ['medical.py','bioinformatics.py','preview.py']}
        write_json(out/'qa.json',q); return {'status':q['status'],'output':str(out),'warnings':len(notes)+len(dups),'cache_hits':sum(x['cache_hit'] for x in records),'human_review_required':True}


def schematic(spec_path,out):
    with qa_run(out):
        s=json.loads(spec_path.read_text(encoding='utf-8')); out.mkdir(parents=True,exist_ok=True); nodes=s['nodes']; require(nodes,'No nodes'); require(s.get('claim'),'Claim required'); ids={n['id'] for n in nodes}; require(len(ids)==len(nodes),'Duplicate node ids'); groups=defaultdict(list)
        for n in nodes: groups[int(n['column'])].append(n)
        cols=sorted(groups); require(cols==list(range(len(cols))),'Use consecutive zero-based columns'); width,height=s.get('size_mm',[183,100]); fig,ax=plt.subplots(figsize=(width/25.4,height/25.4)); ax.set(xlim=(0,1),ylim=(0,1)); ax.axis('off'); positions={}; bw=.68/len(cols); bh=min(.16,.68/max(map(len,groups.values())))
        try:
            for c,ns in groups.items():
                for j,n in enumerate(ns):
                    x=(c+.5)/len(cols); y=1-(j+1)/(len(ns)+1); positions[n['id']]=(x,y)
                    ax.add_patch(FancyBboxPatch((x-bw/2,y-bh/2),bw,bh,boxstyle='round,pad=0.008',facecolor='#E8F0F5' if n.get('role')!='innovation' else '#F7E5D2',edgecolor=PALETTE[0],lw=.8)); ax.text(x,y,n['label'],ha='center',va='center',fontsize=7,wrap=True)
            for a,b in s['edges']:
                require(a in ids and b in ids and a!=b,'Invalid edge'); x,y=positions[a]; X,Y=positions[b]; require(X>x,'Template supports forward edges only; use custom SVG for feedback loops'); ax.add_patch(FancyArrowPatch((x+bw/2,y),(X-bw/2,Y),arrowstyle='-|>',mutation_scale=8,lw=.8,color='#555555'))
            fig.canvas.draw(); renderer=fig.canvas.get_renderer(); require(all(t.get_window_extent(renderer).width<=bw*ax.get_window_extent(renderer).width for t in ax.texts),'Node label too long; insert line breaks or widen figure')
            export(fig,out,int(s.get('dpi',600)))
        finally: plt.close(fig)
        logs=out/'qa-logs'; logs.mkdir(exist_ok=True)
        checks={'svg':upstream('audit_svg_schematic.py',[out/'figure.svg','--json'],logs),'local_font':local_pdf(out/'figure.pdf'),'upstream_font':upstream('audit_pdf_text.py',[out/'figure.pdf','--json'],logs),'upstream_collision':upstream('audit_figure_collisions.py',[out/'figure.pdf','--strict','--json'],logs)}
        result={'status':qa_status(checks),'upstream_svg':checks['svg'],'checks':checks,'pdf_sha256':digest(out/'figure.pdf'),'human_review_required':True}
        write_json(out/'qa.json',result); return result


def main():
    parser=argparse.ArgumentParser(description=__doc__); sub=parser.add_subparsers(dest='cmd',required=True)
    sub.add_parser('types',help='List built-in panel types as JSON; no data is read')
    for name in ['inventory','render','schematic']:
        p=sub.add_parser(name); p.add_argument('input',type=Path); p.add_argument('--out',type=Path,required=True)
    p=sub.add_parser('audit'); p.add_argument('--pdf',type=Path,required=True); p.add_argument('--source',type=Path,required=True); p.add_argument('--alignment',type=Path); p.add_argument('--out',type=Path,required=True)
    a=parser.parse_args()
    if a.cmd=='types':
        print(json.dumps({'panel_types':['image_grid','bar','dot','line','scatter','heatmap',*BIO_TYPES]},ensure_ascii=False)); return 0
    try:
        result=audit(a.pdf,a.source,a.alignment,a.out) if a.cmd=='audit' else globals()[a.cmd](a.input,a.out)
        print(json.dumps(result,ensure_ascii=False)); return 1 if result.get('status')=='FAIL' else 2 if result.get('status')=='BLOCKED' else 0
    except (ValueError,KeyError,OSError) as exc:
        print(json.dumps({'status':'ERROR','reason':str(exc)},ensure_ascii=False),file=sys.stderr); return 2

if __name__=='__main__': raise SystemExit(main())
