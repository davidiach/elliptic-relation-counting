"""Build the two-page brief with ReportLab 4 and the DejaVu font family."""
from pathlib import Path
import sys
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor
from reportlab.lib.styles import ParagraphStyle
from reportlab.platypus import Paragraph
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont

out = sys.argv[1] if len(sys.argv)>1 else 'Zhang-Proof-and-One-Third.pdf'
font = Path('/usr/share/fonts/truetype/dejavu')
for alias, file in [('Book','Serif'), ('Bold','Serif-Bold'), ('UI','Sans'),
                    ('UIB','Sans-Bold'), ('Mono','SansMono')]:
    pdfmetrics.registerFont(TTFont(alias, str(font/('DejaVu'+file+'.ttf'))))
pdfmetrics.registerFontFamily('Book', normal='Book', bold='Bold')
pdfmetrics.registerFontFamily('UI', normal='UI', bold='UIB')
c = canvas.Canvas(out, pagesize=(595,842), invariant=1)
c.setTitle('Zhang’s proof and the one-third target')
c.setAuthor('Codex • Elliptic-curve relation counting')
ink,accent,sub,light,band = [HexColor(a) for a in ('#18263B','#106755','#43566D','#C9D8D8','#EAF4F0')]
def label(x,y,t,size=9,f='UIB',col=accent):
    c.setFillColor(col)
    c.setFont(f,size)
    assert x+pdfmetrics.stringWidth(t,f,size)<559, t
    c.drawString(x,842-y,t)
def line(y):
    c.setStrokeColor(light)
    c.setLineWidth(0.6)
    c.line(43,842-y,552,842-y)
def para(y,t,x=43,width=508,size=10.4,step=15.3,f='Book',col=ink):
    style=ParagraphStyle('copy',fontName=f,fontSize=size,leading=step,textColor=col,
                         splitLongWords=False)
    p=Paragraph(t,style)
    _,h=p.wrap(width,810)
    p.drawOn(c,x,842-y-h)
    return y+h
def header(pg,title,role):
    label(43,41,'ELLIPTIC-CURVE RELATION COUNTING',9)
    label(448,41,'16 DECEMBER 2026',8.5,'UIB',sub)
    line(54)
    label(43,88,title,23,'Book',ink)
    label(43,112,role,10,'UI',sub)
    line(789)
    label(43,809,'RESEARCH NOTE     /     CODEX     /     WORKING DRAFT',8,'UIB',sub)
    label(502,809,'0'+str(pg)+'   /   02',8,'UIB',sub)
def block(y,name,body):
    label(43,y,name,12,'UIB',accent)
    return para(y+10,body)
def bandtext(y,tag,body):
    c.setFillColor(band)
    c.rect(43,842-y-86,509,86,fill=1,stroke=0)
    label(56,y+20,tag,8.5)
    b=para(y+29,body,56,481,10.6,15.2)
    assert b<=y+83,(b,y)
def link(x,y,t,url):
    label(x,y,t,9,'UIB',accent)
    c.linkURL(url,(x,842-y-4,x+pdfmetrics.stringWidth(t,'UIB',9),842-y+10),relative=0)
repo='https://github.com/kzoacn/math/'
release=repo+'releases/tag/ec-dlog-lean-v1'
tree=repo+'tree/50ed6776ed8af0c3823a7fe0f94edb66f8f244a2/preprints/'
paper=tree+'Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026'
ours='https://github.com/davidiach/elliptic-relation-counting/blob/6085626a2099dd8538639da3411ebddc711d964c/MAIN_RESULT.md'

header(1,'Zhang’s proof and the one-third target','01     /     What the exported theorem actually establishes')
bandtext(133,'VERDICT', 'Two external kernels accepted the search proof. It establishes deterministic worst-case <b>L[1/2, c]</b> time for some fixed positive c. The explicit constant √12 comes from a different, written analysis. The general <b>L[1/3]</b> target remains open here.')
y=block(250,'What the machine must do',
        'One fixed deterministic single-tape machine takes an explicit finite field, a smooth elliptic curve and two points P and Q. It returns the least nonnegative integer x with xP = Q or reports that no solution exists. Its clock depends on the field size q alone. The input need not include a group order, a factorization or a subgroup promise.')
y=block(y+29,'Replay of the linked proof',
        'The check ran twice, including a clean download. Both theorem roots bind to the expected statements. The only listed axioms were propositional extensionality, classical choice and quotient soundness.')
y+=23
for a,b in [('Nanoda','81,097 declarations checked without errors'),
            ('con-leche','78,383 declarations accepted in verified mode'),
            ('Statement','169,758,701 bytes, an exact prefix of the full export'),
            ('Linked proof','678,749,903 bytes, checked against the pinned digest')]:
    line(y-14)
    label(43,y,a,9.3,'UIB',ink)
    label(169,y,b,9.2,'UI',sub)
    y+=23
line(y-14)
y=para(y-4,'The tools count inductive blocks differently. The source archive matched 566 Git blobs, and all 506 local module digests in the verification inventory matched. The replay checked the exported object. It did not rebuild the proof from Lean source or separately check a theorem returning the base order.',size=9.4,step=13.7,f='UI',col=sub)
y=block(y+29,'How this changes the project',
        'The fixed-shift paper in our repository assumes a Boolean tensor contraction theorem and gives an expected-time bound for prime-order curves over prime fields. Zhang’s certified result covers a wider class of inputs and improves the asymptotic time guarantee. Our matrix certificate remains a distinct result about preserving rank when aggregating relations.')
assert y<726,y
label(43,740,'PRIMARY SOURCES     /     SELECT TO OPEN',8.2,'UIB',sub)
link(43,763,'Proof release',release)
link(177,763,'December 16 paper',paper)
link(358,763,'Our fixed-shift result',ours)
c.showPage()

header(2,'Where the one-third attempt stops','02     /     Limits of the methods tested and two narrower improvements')
bandtext(133,'THE PARAMETER CONFLICT',
         'Write n for the field bit length and U = n<super>1/3</super>(log<sub>2</sub> n)<super>2/3</super>. The target budget is 2<super>O(U)</super>. Covering exponentially many candidate integers with 2<super>O(U)</super> lists and 2<super>O(U)</super> choices per coordinate requires at least a constant times n/U coordinates. That grows faster than U.')
y=block(249,'A branch for almost every sign pattern',
         'Each independently deformed column has two possible ordinates. In a universal linear recovery rule for the tested net products, interpolation forces at least 2<super>s−7</super> separate branch evaluations for s columns. A seven-column example over the field of 23 elements attains the exceptional count. If every coordinate above requires its own column, that approach exceeds the target budget.')
y=para(y+8,'This is a restriction on a particular projection method. A formula specific to the actual search sum could avoid recovering all those terms. The companion note isolates which arguments survive when only the final scalar is requested.',size=9.4,step=13.6,f='UI',col=sub)
y=block(y+27,'Digit carries change the equations',
         'At radix five, three pairs of independent digits have a common weight bound ending at index 200. When each low digit feeds the higher one, even a redesigned table ending at 360 fails. A 362 × 362 integer minor has determinant 447206 modulo 1000003. This rules out rational weights on that range for the carried problem.')
y=block(y+27,'Two improvements inside the half-time bound',
         '<b>Fewer calls.</b> Wider smoothing scales reduce the number of short-box calls by a factor of order log n per axis, up to constants per axis. In an eight-axis synthetic example the ratio is 7.35 million. The comparison counts calls under a common precision schedule. The time per call may change.')
y=para(y+8,'<b>Less storage.</b> Combining the nodes into one scalar before dividing the common denominator gives a written extension of the earlier streaming method. Under the cited lemmas it removes the long array factor from the December 16 schedule, retaining the same leading time constant. All 2,400 finite arithmetic tests passed.')
y=block(y+27,'A different result on restricted inputs',
         'The accompanying count concerns ordinary curve classes whose group orders split into small blocks. It allows a vanishing fraction of fields. Polynomial time on those inputs depends on a separate written theorem for short annihilators. It leaves large prime-order groups untreated.')
print('Page 2 text ends at', y)
assert y<=776,y
c.showPage()
c.save()
