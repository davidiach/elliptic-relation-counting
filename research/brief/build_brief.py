"""Build the one-page research brief. Requires reportlab; run with Python 3."""
from pathlib import Path
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor
from reportlab.lib.styles import ParagraphStyle
from reportlab.platypus import Paragraph

OUT = Path(__file__).with_name('elliptic-curve-research-brief.pdf')
W,H = 648,864
M=44
INK='#142622'; MUTED='#536862'; TEAL='#126B61'; LIGHT='#E2ECE8'; PAPER='#FAF9F5'; RULE='#CED9D3'
BASE='https://github.com/davidiach/elliptic-relation-counting/blob/main/'
c=canvas.Canvas(str(OUT),pagesize=(W,H),pageCompression=1,invariant=1)
c.setTitle('A sharper theoretical bound for elliptic-curve discrete logarithms')
c.setAuthor('Elliptic Relation Counting Project')
c.setFillColor(HexColor(PAPER)); c.rect(0,0,W,H,fill=1,stroke=0)

def label(x,y,s,size=10,font='Helvetica',color=INK):
    c.setFillColor(HexColor(color)); c.setFont(font,size); c.drawString(x,H-y,s)

def right(x,y,s,size=10,font='Helvetica',color=INK):
    c.setFillColor(HexColor(color)); c.setFont(font,size); c.drawRightString(x,H-y,s)

def para(x,y,s,width=W-2*M,size=12.3,leading=16.5,color=INK,font='Helvetica'):
    style=ParagraphStyle('p',fontName=font,fontSize=size,leading=leading,textColor=HexColor(color),spaceBefore=0,spaceAfter=0)
    p=Paragraph(s,style); _,h=p.wrap(width,H); p.drawOn(c,x,H-y-h); return y+h

def rule(y):
    c.setStrokeColor(HexColor(RULE)); c.setLineWidth(.7); c.line(M,H-y,W-M,H-y)

def box(x,y,w,h,fill):
    c.setFillColor(HexColor(fill)); c.roundRect(x,H-y-h,w,h,3,stroke=0,fill=1)

# Masthead
label(M,32,'ELLIPTIC RELATION COUNTING PROJECT',9.5,'Helvetica-Bold',TEAL)
right(W-M,32,'RESEARCH BRIEF  /  03 DEC 2026',9.5,'Helvetica',MUTED)
rule(44)
label(M,82,'A sharper theoretical bound for',29,'Times-Bold')
label(M,115,'elliptic-curve discrete logarithms',29,'Times-Bold')
para(M,130,'Two conditional advances in the mathematics behind a fundamental cryptographic problem.',size=13.1,leading=17.2,color=MUTED)
para(M,178,'Given two elliptic-curve points, P and Q = kP, the discrete-log problem asks us to recover the hidden number k. It is easy to compute Q from k, but difficult to reverse. Our work studies the asymptotic cost of that reversal.',size=12.3,leading=16.5)

# Quantitative result
rule(239)
label(M,262,'01  /  A SMALLER EXPONENT',10,'Helvetica-Bold',TEAL)
label(M,300,'64.8%',34,'Helvetica-Bold',TEAL)
para(M+128,274,'lower leading time-exponent coefficient vs. the<br/>simplex draft (58.1% vs. compressed search).',width=W-2*M-128,size=12.1,leading=16.3)
label(M,324,'LEADING COEFFICIENT C IN THE CONDITIONAL LOG-TIME BOUND',9.1,'Helvetica-Bold',MUTED)
# Chart: common zero baseline
x0=M+171; maxbar=306
for y,name,v,fill in [(336,'Simplex draft',32.1569516597,'#A7B9B2'),(363,'Compressed-search draft',27.0138774237,'#A7B9B2'),(390,'Our v4 result',11.31486814,TEAL)]:
    bold=name.startswith('Our')
    label(M,y+13,name,10.7,'Helvetica-Bold' if bold else 'Helvetica',INK)
    box(x0,y,maxbar,18,LIGHT)
    box(x0,y,maxbar*v/32.1569516597,18,fill)
    right(W-M,y+13,f'{v:.2f}',11.6,'Helvetica-Bold' if bold else 'Helvetica',TEAL if bold else INK)
para(M,420,'For a b-bit field in v4\'s curve and subgroup class, the bound on log<sub>2</sub>(expected time) is (C + o(1)) b / (log<sub>2</sub> b)<super>1/4</super>. The v4 log-space coefficient is 5.65743. A smaller C means a sharper theoretical upper bound, not a measured speedup.',size=11.2,leading=15,color=MUTED)

# Qualitative result
rule(480)
label(M,503,'02  /  A DIFFERENT MATHEMATICAL FOUNDATION',10,'Helvetica-Bold',TEAL)
para(M,516,'<b>Our fixed-shift paper shows that a large system of equations can be compressed without losing the information needed for a unique answer.</b> It proves a polynomial determinant certificate. Random evaluation gives a zero-error algorithm on the same subexponential expected-time scale, with randomness proportional to b in expectation.',size=12.2,leading=16.2)
para(M,600,'This result applies to curves whose full rational group has prime order. It assumes the closed Boolean contraction theorem of Liu, Zhang and Ren, not the extra finite-packet interface used in v4. Akshima et al. previously obtained the same asymptotic scale; our contribution is a different reduction.',size=11.5,leading=15.4)

# Limits and provenance
rule(665)
label(M,685,'WHAT THIS DOES NOT ESTABLISH',10,'Helvetica-Bold',TEAL)
para(M,697,'The v4 numerical bound assumes the finite-packet interface A.1 and inherited estimates. Neither paper demonstrates a cryptographic-scale speedup over Pollard\'s rho. Uniform deterministic selection at the new time scale is open. The repository records finite checks, not independent human verification of the general proofs.',size=11.5,leading=15.4)
rule(767)
label(M,786,'READ THE RESEARCH',9,'Helvetica-Bold',TEAL)
para(M,793,f'<link href="{BASE}derivations/v4-guide.md" color="{TEAL}"><u>v4 derivations and baselines</u></link>  /  <link href="{BASE}MAIN_RESULT.md" color="{TEAL}"><u>Fixed-shift theorem</u></link>  /  <link href="{BASE}COMPARATIVE_AUDIT.md" color="{TEAL}"><u>Comparative audit</u></link>',size=10.4,leading=13)
label(M,831,'github.com/davidiach/elliptic-relation-counting',10.2,'Helvetica-Bold',INK)
right(W-M,831,'Project lead: David Iach  /  AI-assisted research',9.1,'Helvetica',MUTED)
c.showPage(); c.save()
