"""Generate an editable Chinese manuscript with OMML equations and export via Writer."""
from pathlib import Path
from tempfile import TemporaryDirectory
import os,re,subprocess
import docx
from docx.shared import Mm,Pt,RGBColor
from docx.oxml import OxmlElement as E
from docx.oxml.ns import qn
from docx.enum.text import WD_ALIGN_PARAGRAPH as P, WD_TAB_ALIGNMENT
from docx.enum.table import WD_TABLE_ALIGNMENT, WD_CELL_VERTICAL_ALIGNMENT

root=Path(__file__).resolve().parent
os.chdir(root)
name="HSR_two_path_zh"
source=Path('manuscript.md').read_text(encoding='utf8')
title=source.splitlines()[0][2:]
navy="17374D"
teal="00686B"
black="151E24"
body="Noto Serif CJK SC"
sans="Noto Sans CJK SC"
def tag(parent,key,**attrs):
    n=E('w:'+key)
    for k,v in attrs.items(): n.set(qn('w:'+k),str(v))
    parent.append(n)
    return n

def font(run,pts=10.5,cn=body,latin='Times New Roman',color=black,bold=None):
    run.font.name=latin
    run.font.size=Pt(pts)
    run.font.color.rgb=RGBColor.from_string(color)
    if bold is not None:run.font.bold=bold
    pr=run._element.get_or_add_rPr()
    pr.rFonts.set(qn('w:eastAsia'),cn)
    tag(pr,'lang',val='en-US',eastAsia='zh-CN')

def spacing(p,line,before=0,after=0,indent=0,align=P.JUSTIFY):
    p.alignment=align
    f=p.paragraph_format
    f.space_before=Pt(before)
    f.space_after=Pt(after)
    f.line_spacing=Pt(line)
    f.first_line_indent=Pt(indent)
    f.widow_control=True
    f.keep_with_next=False
    f.keep_together=False
    tag(p._p.get_or_add_pPr(),'snapToGrid',val=0)
    return f

def border(p,place):
    bd=tag(p._p.get_or_add_pPr(),'pBdr')
    tag(bd,place,val='single',sz=6,space=5,color='7C9AA8')

def furniture(sec):
    sec.page_width=Mm(210);sec.page_height=Mm(297)
    sec.top_margin=Mm(22);sec.bottom_margin=Mm(21)
    sec.left_margin=sec.right_margin=Mm(22)
    sec.header_distance=Mm(10);sec.footer_distance=Mm(10)
    h=sec.header.paragraphs[0];f=sec.footer.paragraphs[0]
    from docx.enum.text import WD_TAB_ALIGNMENT
    for p in (h,f):
        p.style='Normal'
        spacing(p,13,align=P.LEFT)
        p.paragraph_format.tab_stops.add_tab_stop(Mm(165),WD_TAB_ALIGNMENT.RIGHT)
    font(h.add_run('铁路移动通信研究'),8.5,sans,'Arial',teal,True)
    font(h.add_run('\t非连续上行导频与近时延双径估计'),8.5,sans,'Arial',navy)
    border(h,'bottom')
    font(f.add_run('中文初稿'),8,sans,'Arial','627987')
    font(f.add_run('\t'),8.5)
    for i,key in enumerate(['PAGE','NUMPAGES']):
        if i:font(f.add_run('  /  '),8.5,sans,'Arial',teal)
        field=tag(f._p,'fldSimple',instr=key)
        run=tag(field,'r');tag(run,'t').text='1'

def format_document(d):
    d.core_properties.title=title
    d.core_properties.author=''
    d.core_properties.subject='高速铁路双径相对时延与差分多普勒估计'
    furniture(d.sections[0])
    base=d.styles['Normal']
    font(base,11.5)
    base.paragraph_format.space_after=Pt(0)
    for s in d.styles:
        if s.name in ('Body Text','First Paragraph','Compact'):
            s.paragraph_format.first_line_indent=Pt(0)
    numbers=[]
    page=1
    new=False
    for p in list(d.paragraphs):
        txt=p.text.strip()
        if txt=='PAGEBOUNDARY':
            new=True;page+=1
            p._p.getparent().remove(p._p)
            continue
        heading=p.style.name.startswith('Heading')
        if not heading:p.style='Normal'
        f=spacing(p,22.5 if page in (1,2,5,9,11,12,14) else 24,0,6,23)
        if new and txt:
            f.page_break_before=True
            new=False
        if heading:
            level=int(p.style.name[-1])
            if level==1:
                p.clear()
                r=p.add_run('高速铁路非连续上行导频条件下\n近时延双径可辨识性分析与参数估计')
                font(r,18,sans,'Arial',navy,True)
                f=spacing(p,30,4,18,align=P.CENTER)
            else:
                big=level==2
                f=spacing(p,26 if big else 22,9 if big else 7,7,align=P.LEFT)
                for r in p.runs:font(r,14 if big else 11.5,sans,'Arial',navy if big else teal,True)
            f.keep_with_next=True
        elif p._p.xpath('.//m:oMathPara'):
            eq=p._p.xpath('.//m:oMath')[0]
            p._p.remove(p._p.xpath('.//m:oMathPara')[0])
            k=1+len(numbers)
            numbers.append(k)
            f=spacing(p,28,6,10,align=P.LEFT)
            f.tab_stops.add_tab_stop(Mm(83),WD_TAB_ALIGNMENT.CENTER)
            f.tab_stops.add_tab_stop(Mm(165),WD_TAB_ALIGNMENT.RIGHT)
            p.add_run().add_tab()
            p._p.append(eq)
            font(p.add_run('\t('+str(k)+')'),11)
            f.line_spacing=1.12
            f.keep_together=True
        elif p._p.xpath('.//w:drawing'):
            f=spacing(p,20,2,1,align=P.CENTER)
            f.line_spacing=1.0
            f.keep_with_next=True
        elif re.match(r'^[图表] \d',txt):
            f=spacing(p,17,4,7,align=P.CENTER)
            f.keep_with_next=txt.startswith('表')
            for r in p.runs:font(r,9,sans,'Arial',navy,False)
        elif txt.startswith(('摘要','关键词')):
            f=spacing(p,19.5,0,8)
            for r in p.runs:font(r,10.5,sans if r.bold else body,'Times New Roman',teal if r.bold else black)
        elif re.match(r'^\[\d+\]',txt):
            f=spacing(p,17,0,8,-18,P.LEFT);f.left_indent=Pt(18)
            f.keep_together=True
            for r in p.runs:font(r,11)
        else:
            if txt.startswith(('命题','定理','证明','（i')):f.first_line_indent=Pt(0)
            for r in p.runs:font(r,11.5,sans if r.bold else body,'Times New Roman',navy if r.bold else black)
    assert len(numbers)==18
    for sh in d.inline_shapes:
        sh.height=int(sh.height*Mm(156)/sh.width);sh.width=Mm(156)
    for k,tab in enumerate(d.tables):
        tab.alignment=WD_TABLE_ALIGNMENT.CENTER
        tab.autofit=False
        cols=([53,55,58],[32,30,23,21,21,39],[19,26,26,26,34,35],[31,18,18,18,18,63])[k]
        for j,w in enumerate(cols):tab.columns[j].width=Mm(w)
        tb=tag(tab._tbl.tblPr,'tblBorders')
        for edge in ['top','bottom','insideH','insideV','left','right']:
            tag(tb,edge,val='single' if edge in ('top','bottom') else 'nil',sz=8,color=navy)
        for i,row in enumerate(tab.rows):
            rr=row._tr.get_or_add_trPr()
            tag(rr,'cantSplit')
            if not i:tag(rr,'tblHeader')
            for j,cell in enumerate(row.cells):
                cell.width=Mm(cols[j])
                cell.vertical_alignment=WD_CELL_VERTICAL_ALIGNMENT.CENTER
                if not i:
                    cp=cell._tc.get_or_add_tcPr()
                    tag(cp,'shd',fill='E5F0F2')
                    tag(tag(cp,'tcBorders'),'bottom',val='single',sz='5',color='62828D')
                for p in cell.paragraphs:
                    p.style='Normal'
                    fmt=spacing(p,15,3,3,0,P.CENTER)
                    fmt.keep_with_next=i!=len(tab.rows)-1
                    for r in p.runs:font(r,9 if not i else 10,sans if not i else body,'Times New Roman',navy if not i else black,not i)

with TemporaryDirectory() as temp:
    tmp=Path(temp)
    md=source.replace('<!--page-->','PAGEBOUNDARY')
    md=re.sub(r'^\[(\d+)\]',r'\\[\1\\]',md,flags=re.M)
    md=re.sub(r'\\qquad \(\d+\) \$\$',r'$$',md)
    subprocess.run(['pandoc','-f','markdown+tex_math_dollars-smart','-t','docx','-o',str(tmp/'base.docx')],input=md,text=True,check=True)
    d=docx.Document(tmp/'base.docx')
    format_document(d)
    assert len(d.tables)==4 and len(d.inline_shapes)==2
    assert len(d._element.xpath('.//m:oMath'))>100
    assert '$' not in ''.join(p.text for p in d.paragraphs)
    d.save(name+'.docx')
    subprocess.run(['soffice','-env:UserInstallation='+(tmp/'profile').as_uri(),'--headless','--convert-to','pdf','--outdir',str(root),name+'.docx'],check=True)
