"""Build team/NANO120A_plan.xlsx: task list + Gantt bars (conditional formatting, so editing Start/End moves the bars).
Run: python team/build_gantt.py
"""
import datetime as dt, openpyxl
from openpyxl.styles import PatternFill, Font, Alignment, Border, Side
from openpyxl.formatting.rule import FormulaRule
from openpyxl.utils import get_column_letter as L
D=lambda m,d: dt.date(2027,m,d)
rows=[ # code, task, start, end, who, phase, change note
(1,"Finalize experiment testing plan",D(1,4),D(1,8),"Everyone","Setup","Same"),
(2,"Obtain materials (thin substrate film, black coat, oxidized Si pieces) and equipment access (vacuum chamber with IR window, rotary-vane pump, close-up IR lens)",D(1,4),D(1,15),"Osama","Setup","Steel dropped; rotary-vane pump added (vacuum < 0.3 Pa)"),
(3,"Identify IR camera model and raw data export; learn heat-mapping procedure",D(1,4),D(1,15),"Max","Setup","Same"),
(4,"Design and assemble test setup (heater clamp on Al post, spring cold clamp, Arduino + MOSFET PWM, thermocouple, vacuum + IR window)",D(1,4),D(1,22),"Rohan","Setup","Same"),
(5,"Analysis code (rise maps, width average, ln fit, k from decay length) tested on simulated data",D(1,11),D(1,29),"Ilya","Analysis","Steady-state decay length replaces Angstrom; draft in model/analysis.py"),
(6,"Calibrate camera through the window against a thermocouple; measure eps_back of the bare substrate; vacuum check",D(1,18),D(1,29),"Max","Setup","eps_back added (one coated face)"),
(7,"Nano3 training: confirm tools for SiO2 and AlN, substrate temperature, film stress, substrate allowed in chamber",D(1,11),D(2,5),"Ilya, Osama","Deposition","SiO2 added"),
(8,"Test bare substrate strips (control samples)",D(1,25),D(2,5),"Max","Measurement","Steel strip dropped"),
("MS1","Milestone 1 - Bare strips repeat L_sub within 3% and match the predicted 0.28 mm within 15%",D(2,5),D(2,5),"","Milestone","Pass criterion changed (no steel)"),
(9,"Test deposition: ~1 um AlN on ONE side of the substrate + an oxidized Si witness piece; check curl",D(2,8),D(2,10),"Ilya, Osama","Deposition","Same"),
("MS2","Milestone 2 - Go/no-go on one-sided films (if they curl: lower temperature, film on both sides, or SiN membrane windows)",D(2,10),D(2,10),"","Milestone","Same"),
(10,"Optional: set up 3 omega with PB's lab on the Si witness pieces",D(1,25),D(2,19),"Rohan","Setup","Optional"),
(11,"Depositions: 1 um SiO2 and 0.5/1/2/4 um AlN on the substrate (3 strips each) + Si witness piece in every run",D(2,11),D(2,24),"Ilya, Osama","Deposition","SiO2 comparison added"),
(12,"Characterize films: thickness (profilometer/ellipsometer on witness), roughness + grain size (AFM), strip curl",D(2,15),D(2,26),"Rohan","Measurement","Same"),
("MS3","Milestone 3 - Films characterized",D(2,26),D(2,26),"","Milestone","Same"),
(13,"In-plane IR measurements (steady state, vacuum): each film strip with a bare strip in the same frame; eps_back on one SiO2 and one AlN strip",D(2,22),D(3,5),"Max","Measurement","Steady state replaces Angstrom"),
(14,"Optional: cross-plane 3 omega on the Si witness pieces",D(2,24),D(3,8),"Rohan","Measurement","Optional"),
("MS4","Milestone 4 - All thermal measurements complete",D(3,8),D(3,8),"","Milestone","Same"),
(15,"Analysis: k_film for every strip with error bars, AlN/SiO2 ratio, k vs AlN thickness",D(2,26),D(3,12),"Ilya","Analysis","Per-strip decay length replaces the slope method"),
("MS5","Milestone 5 - k reported with error bars (pass: 1 sigma < 15%, 3 strips per type agree, AlN/SiO2 ratio > 1 by 3 sigma)",D(3,12),D(3,12),"","Milestone","Pass criterion updated"),
(16,"Prepare presentation and plan for 120B",D(3,1),D(3,15),"Everyone","Analysis","Same"),
]
wb=openpyxl.Workbook(); ws=wb.active; ws.title="Plan + Gantt"
hdr=["Code #","Task","Start","End","Responsible","Phase","What changed vs. old plan"]
ws["A1"]="NANO 120A plan (updated Dec 12, 2026): SiO2 vs AlN and an AlN thickness series on one side of a thin substrate, IR camera in vacuum, steady-state decay length"
ws["A1"].font=Font(bold=True,size=12)
R0=3; first=R0+1
for j,h in enumerate(hdr,1):
    c=ws.cell(R0,j,h); c.font=Font(bold=True,color="FFFFFF"); c.fill=PatternFill("solid",fgColor="404040"); c.alignment=Alignment(vertical="center",wrap_text=True)
for i,r in enumerate(rows):
    for j,v in enumerate(r,1):
        c=ws.cell(first+i,j,v); c.alignment=Alignment(vertical="center",wrap_text=(j in (2,7)))
        if j in (3,4): c.number_format="mmm d"
    if r[5]=="Milestone":
        for j in range(1,8): ws.cell(first+i,j).font=Font(bold=True)
last=first+len(rows)-1
widths={1:7,2:58,3:8,4:8,5:11,6:11,7:30}
for j,w in widths.items(): ws.column_dimensions[L(j)].width=w
# gantt grid
G0=9; days=[D(1,4)+dt.timedelta(d) for d in range((D(3,15)-D(1,4)).days+1)]
thin=Side(style="thin",color="DDDDDD")
for k,day in enumerate(days):
    col=G0+k; cl=L(col)
    ws.column_dimensions[cl].width=2.6
    if day.day==1 or k==0: ws.cell(R0-1,col,day.strftime("%b")).font=Font(bold=True)
    c=ws.cell(R0,col,day); c.number_format="d"; c.font=Font(size=7,bold=True,color="FFFFFF"); c.fill=PatternFill("solid",fgColor="404040"); c.alignment=Alignment(horizontal="center",text_rotation=90 if False else 0)
    for rr in range(first,last+1):
        ws.cell(rr,col).border=Border(left=thin if day.weekday()==0 else None, bottom=thin)
        if day.weekday()>=5: ws.cell(rr,col).fill=PatternFill("solid",fgColor="F3F3F3")
rng=f"{L(G0)}{first}:{L(G0+len(days)-1)}{last}"
colors={"Setup":"9FC5E8","Deposition":"F4B183","Measurement":"B4A7D6","Analysis":"A9D18E","Milestone":"C00000"}
for ph,colr in colors.items():
    f=f'AND({L(G0)}${R0}>=$C{first},{L(G0)}${R0}<=$D{first},$F{first}="{ph}")'
    ws.conditional_formatting.add(rng,FormulaRule(formula=[f],fill=PatternFill("solid",start_color=colr,end_color=colr),stopIfTrue=True))
for rr in range(first,last+1): ws.row_dimensions[rr].height=30
ws.freeze_panes=ws.cell(R0+1,3)
# legend
lr=last+2; ws.cell(lr,2,"Bar colors (change Start/End dates and the bars move):").font=Font(bold=True)
for i,(ph,colr) in enumerate(colors.items()):
    ws.cell(lr+1+i,1).fill=PatternFill("solid",fgColor=colr); ws.cell(lr+1+i,2,ph)
ws.cell(lr+7,2,"Built by team/build_gantt.py. The last column says what changed from the team's original timeline sheet.")
import os
wb.save(os.path.join(os.path.dirname(os.path.abspath(__file__)), "NANO120A_plan.xlsx"))
print(len(rows),"rows", len(days),"days")
