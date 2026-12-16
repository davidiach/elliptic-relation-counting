"""Build the two-page brief with ReportLab 4 and the DejaVu font family."""
from pathlib import Path
import sys
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor
from reportlab.lib.styles import ParagraphStyle
from reportlab.platypus import Paragraph
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont

out = sys.argv[1] if len(sys.argv)>1 else 'Joint-Index-and-Coverage.pdf'
font = Path('/usr/share/fonts/truetype/dejavu')
for alias, file in [('Book','Serif'), ('Bold','Serif-Bold'), ('UI','Sans'),
                    ('UIB','Sans-Bold'), ('Mono','SansMono')]:
    pdfmetrics.registerFont(TTFont(alias, str(font/('DejaVu'+file+'.ttf'))))
pdfmetrics.registerFontFamily('Book', normal='Book', bold='Bold')
pdfmetrics.registerFontFamily('UI', normal='UI', bold='UIB')
c = canvas.Canvas(out, pagesize=(595,842), invariant=1)
c.setTitle('Elliptic curve discrete logarithms in polynomial space')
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
    label(502,809,'0'+str(pg)+'   /   03',8,'UIB',sub)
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

sup='https://github.com/kzoacn/math/blob/50ed6776ed8af0c3823a7fe0f94edb66f8f244a2/preprints/A-deterministic-subexponential-algorithm-for-elliptic-curve-discrete-logarithms-December-15-2026/supplement/'
def formula(y, t, size=13.7):
    label(57,y,t,size,'Book',ink)
def section(y, name, text, ceiling):
    bottom=block(y,name,text)
    assert bottom < ceiling, (name,bottom)
def row(y, values, stops, font='UI', size=9.7):
    for i,(x,v) in enumerate(zip(stops,values)):
        w=pdfmetrics.stringWidth(v,font,size)
        assert x+w<(stops+[558])[i+1]-3,(x,v,w)
        label(x,y,v,size,font,ink if font=='UI' else accent)
def boundary(y):
    c.setLineWidth(0.35)
    c.setStrokeColor(light)
    c.line(43,842-y,552,842-y)

header(1,'A smaller constant in polynomial space','ELLIPTIC CURVE DISCRETE LOGARITHMS     /     DETERMINISTIC BIT COMPLEXITY')
bandtext(137,'MAIN FINDING  /  ALL CURVES, POLYNOMIAL WORKSPACE',
    'A change of variables lowers the leading coefficient from <b>13.84325 to 13.74773</b>. The exponent stays at one half. Zhang’s faster algorithm with more workspace still has the best general time bound in this comparison.')
cols=[43,244,381]
row(257,['SETTING','ZHANG','THIS ANALYSIS'],cols,'UIB',9)
boundary(266)
row(286,['All inputs, polynomial space','√24 + √80','3√21'],cols)
boundary(297)
row(317,['All inputs, more space','√12','Unchanged'],cols)
boundary(328)
row(348,['Selected orders, polynomial space','L[1/3, O(1)]','L[1/3, 6.5] at a fixed cap'],cols)
boundary(359)
b=para(375,'The first two rows give c in exp((c + o(1)) √(log q · log log q)). The third has a different time scale and applies only after a deterministic test. All entries are asymptotic upper bounds. The table gives no finite-size speed estimate.',size=10.1)
assert b<447
section(464,'Why combining indices helps',
    'In Zhang’s polynomial-space proof, two indices enter the power of a variable unit only through their sum after scaling. Dividing that sum into two balanced digits makes the largest exponent smaller. The phase calculation can still use the original indices. Page 2 shows the cost of the extra digit.',580)
section(590,'What the one-third result adds',
    'Zhang already reached one third for restricted orders, and 16/49 for a different coverage guarantee. The new calculation matches upper and lower counts at a specified block size and reduces the exceptional set of fields. Page 3 gives the quantifiers.',689)
b=para(699,'<b>Verification.</b> Lean checks the change of variables and the constant comparison. The complete complexity and counting arguments are written proofs. They depend on Zhang’s cited lemmas and await independent review.',size=9.7,step=14.1)
assert b<765
link(43,772,'Polynomial-space baseline',sup+'paper/poly.tex')
link(243,772,'General time baseline',paper)
link(414,772,'Restricted baseline',sup+'research/nested-blocks.md')
c.showPage()

header(2,'Split the Laurent exponent once','01     /     THE POLYNOMIAL-SPACE ARGUMENT')
section(151,'The variable that matters',
    'Write the Laurent exponent as w = bj + k. The scalar digits x enter a quotient through terms such as wx. Set w = Rh + r with 0 ≤ r &lt; R. Recover k = Rh + r − bj exactly, including for negative w. The product becomes R(hx) + rx, and the fixed R can be absorbed into the base.',250)
formula(266,'w = bj + k = Rh + r                         wx = R(hx) + rx')
section(303,'Cost of the substitution',
    'Use Zhang’s scalar radix scale B and take u = 3. The energy cutoff K is on the scale B⁸. The Laurent exponent has size at most B⁷ up to lower-order factors. Choose R on the scale B⁷⁄². Both new digits fit this scale, yielding a unit-exponent budget J on the scale B⁹⁄² after multiplication by x.',411)
b=para(413,'The energy still depends on j. At a fixed interpolation node, its power is represented by one field element and handled separately by Fourier inversion. Charging this power to J would erase the improvement.')
assert b<493
cols=[43,334,454]
row(511,['COST ACROSS NODES','EXPRESSION','POWER OF B'],cols,'UIB',8.7)
boundary(520)
for y,vals in [(540,['Original field nodes','KJ','12.5']), (563,['Auxiliary primes and power frequencies','J²','9']), (586,['Energy and scalar restrictions','KB²','10']), (609,['Product before Gaussian summation','K²J³B²','31.5'])]:
    row(y,vals,cols)
    boundary(y+7)
b=para(632,'With <b>a</b> scalar digits and d ≈ a/3 quotients, the Gaussian estimate adds a term from a + 6d dimensions and intervals combined. For the dimension parameter c = √21 the coefficient is',size=10.1)
assert b<687
formula(706,'63 / (2c) + 3c / 2 = 3√21  <  √24 + √80')
b=para(721,'The other work costs at most B⁵⁶ up to lower-order factors, below the B⁶³ equivalent of the full bound. The archive gives the complete calculation in joint-clock.md.',size=9.5,step=13.4)
assert b<761
link(43,773,'Coordinate precedent',sup+'notes/residue-shell.md')
link(226,773,'Earlier digit comparison',sup+'notes/blocks.md')
link(424,773,'Energy treatment',sup+'notes/stream-window.md')
c.showPage()

header(3,'Who qualifies for one-third time?','02     /     A MATCHING COUNT AT A FIXED BLOCK SIZE')
section(150,'Which fields and curves enter the count',
    'Take q = p or p² in [X, 2X], counting the two cases separately. Let L = log X and v = log L, with natural logs. Count ordinary isomorphism classes over each field. The algorithm tests whether it can decompose the group order into factors small enough for a faster solve.',255)
formula(269,'Block size on a natural log scale       W = L⁷⁄¹² v⁵⁄¹²',13.2)
formula(300,'Log time scale                                    V = L¹⁄³ v²⁄³',13.2)
formula(331,'Log loss in the class count                 S = L⁵⁄¹² v⁷⁄¹²',13.2)
bandtext(356,'LEADING TERM IN THE COVERAGE LOSS',
    'Both the number passing the deterministic test and the total number admitting such a decomposition equal <b>q exp(−(5/12 + o(1)) S)</b> on this scale. This is a vanishing fraction, even though its size is q raised to a power approaching one.')
b=para(460,'For q = p^a the number of excluded fields is at most O(X^(1/a) exp(−cH)) for a constant c &gt; 0 and H = V²/W. For every accepted curve, including those over excluded fields, the time bound is exp((6.5 + o(1)) V) with polynomial workspace.',size=10.2)
assert b<544
section(557,'Why the lower and upper counts meet',
    'The lower bound spreads the prime draws across disjoint intervals and conditions their displacements to sum to zero. This removes a leading loss in the probability of one order. A moment estimate controls the discarded choices. For the upper bound, any allowed factorization forces every prime divisor below the threshold, so a smooth-number bound applies.',684)
b=para(692,'<b>Scope.</b> The leading losses agree. A ratio tending to one would be a stronger statement. A large prime order above the cap cannot pass. See sharp-third.md and endpoint-constant.md for the two proofs.',size=9.9,step=14.3)
assert b<762
link(43,773,'Original nested construction',sup+'research/nested-blocks.md')
link(252,773,'Ford’s integral bounds','https://arxiv.org/pdf/1910.08209')
link(425,773,'Class estimates',sup+'research/smooth-part.md')
c.showPage()
c.save()
