from pathlib import Path
import pandas as pd
from reportlab.lib import colors
from reportlab.lib.styles import getSampleStyleSheet, ParagraphStyle
from reportlab.lib.enums import TA_LEFT
from reportlab.lib.pagesizes import A4
from reportlab.platypus import SimpleDocTemplate,Paragraph,Spacer,Table,TableStyle,PageBreak
P=Path(__file__).parent; R=P/'results';pdf=R/'PlantCellTwin_CrossStressor_TechnicalNote.pdf'
styles=getSampleStyleSheet(); styles.add(ParagraphStyle(name='Kicker',fontSize=10,leading=13,textColor=colors.HexColor('#327963'),spaceAfter=9));styles['Title'].fontSize=24;styles['Title'].leading=28;styles['Title'].alignment=TA_LEFT
styles['Heading2'].textColor=colors.HexColor('#12604a');styles['BodyText'].fontSize=10;styles['BodyText'].leading=14;styles['BodyText'].spaceAfter=8
story=[]
def p(s,style='BodyText'):story.append(Paragraph(s,styles[style]))
def table(data,widths):
 t=Table(data,colWidths=widths,repeatRows=1);t.setStyle(TableStyle([('BACKGROUND',(0,0),(-1,0),colors.HexColor('#14644d')),('TEXTCOLOR',(0,0),(-1,0),colors.white),('FONTNAME',(0,0),(-1,0),'Helvetica-Bold'),('ROWBACKGROUNDS',(0,1),(-1,-1),[colors.HexColor('#eef6f3'),colors.white]),('FONTNAME',(0,1),(-1,-1),'Helvetica'),('FONTSIZE',(0,0),(-1,-1),9),('BOTTOMPADDING',(0,0),(-1,-1),7),('TOPPADDING',(0,0),(-1,-1),7),('VALIGN',(0,0),(-1,-1),'TOP')]));story.append(t);story.append(Spacer(1,10))
p('PLANT CELL TWIN  |  EXPLORATORY TECHNICAL NOTE  |  24 DEC 2026','Kicker')
p('A cross-stressor test of the PlantCellTwin root defense panel','Title')
p('Prepared for Lissandra Kruse Fuganti • AI-assisted reanalysis of public NASA OSDR data. Not peer reviewed.')
p('Key result','Heading2')
p('The previously defined twelve-gene root panel did not show a statistically robust, uniform increase under lunar regolith exposure. Three genes retained a positive direction across the explored contrasts and sample-exclusion checks: <b>PUB23, ERF017 and JAZ1</b>. These are hypotheses for future validation, not validated indicators of adaptation, damage or recovery.')
p('Design and data','Heading2')
p('OSD-7: compare spaceflight with matched ground controls separately for shoots, hypocotyls and roots (5+5 each; pooled WS/Col-0 tissue samples, 12 days). NASA normalized ATH1 microarray values were used on the existing log scale. OSD-476: compare Apollo 11, 12 and 17 regolith with JSC-1A controls (Col-0 aerial tissue, 20 days). The NASA RNA-seq table includes 4 samples per Apollo and 8 JSC controls. The original publication reports 4 controls and 3 usable Apollo 11 samples. We test both control definitions and all possible A11 omissions without silently choosing the excluded sample.')
p('Fixed-panel results','Heading2')
r=pd.read_csv(R/'panel_permutation.csv')
def row(label,key):
 x=r[r.contrast==key].iloc[0];return [label,f"{int(x.genes_up)}/12",f"{x.module_delta_z:+.3f}",f"{x.p_exact_two_sided:.3f}",'--' if pd.isna(x.q_BH) else f"{x.q_BH:.3f}"]
table([['Contrast','Genes up','Module Δz','p (exact)','BH q'],row('Flight shoot','Shoot'),row('Flight hypocotyl','Hypocotyl'),row('Flight root (discovery)','Root')]+[row(f'Apollo {n}, {k} controls',f'Apollo{n}_{k}controls') for n in [11,12,17] for k in [8,4]],[164,66,75,73,73])
p('Module statistic: average standardized expression by sample; exact two-sided label permutation. No module passed BH correction across the eight non-root comparisons. The three lunar contrasts share controls and are not independent. Permutations are exploratory; physical plate blocks need verification. A provisional paired sensitivity returned p=0.875, 0.375, 0.875.')
story.append(PageBreak())
p('CANDIDATE EVIDENCE  |  DIRECT ARABIDOPSIS TRANSCRIPT DATA','Kicker')
p('Three candidates, one important limitation','Title')
tab=pd.read_csv(R/'prior_panel.csv',index_col=0)
data=[['Gene (TAIR ID)','Flight shoot','Apollo 11','Apollo 12','Apollo 17']]
for loc in ['AT2G35930','AT1G19210','AT1G19180','AT5G59820']:
 x=tab.loc[loc]; data.append([f"{x.prior_panel_symbol} ({loc})",f"{x.Shoot_lfc:+.2f}",*[f"{x[f'Apollo{n}_lfc']:+.2f}" for n in [11,12,17]]])
table(data,[157,74,73,73,73])
p('Numbers: flight minus ground (mean log2 microarray expression); Apollo minus JSC-1A (NASA DESeq2 log2 fold change, 8 controls). Comparable directions, not directly comparable magnitudes. Three first rows remain positive in the alternative 4-control analysis and every A11 leave-one-out check; ZAT12 does not.')
p('<b>PUB23:</b> plant U-box E3 ligase, involved in water-stress and immune negative regulation. <b>ERF017:</b> AP2/ERF family transcription factor; specific gravity mechanism remains unproven. <b>JAZ1:</b> jasmonate-response repressor; transcript and protein abundance can differ. Each has a biologically plausible role but none is significant across all three lunar contrasts and flight shoot.')
p('Interpretation and next steps','Heading2')
p('Across 18,140 shared loci, genome-wide rank concordance is weak: shoot versus lunar rho 0.048–0.128; hypocotyl 0.101–0.156; roots negative. This argues against a universal root-derived signature. The most informative next test is a frozen candidate panel in a separate flight experiment with matched genotype, tissue and development, and paired growth/recovery phenotypes. OSD-16 proteomics should be checked for detection and direction. Ferl et al. already compared the TAGES RNA/protein layers (34 overlapping differentially expressed genes/proteins), so it is not an independent replication. The protein data were not reanalyzed in this pilot.')
p('Reproducibility and primary sources','Heading2')
p('The package contains compare.py, a frozen download manifest with SHA-256 checksums, gene-level and module-level results, and sample-exclusion tables. No private AWG data were included.')
p('PlantCellTwin: <link href="https://doi.org/10.5281/zenodo.22862715" color="#12604a">10.5281/zenodo.22862715</link><br/>NASA: <link href="https://osdr.nasa.gov/bio/repo/data/studies/OSD-7" color="#12604a">OSD-7</link>; <link href="https://osdr.nasa.gov/bio/repo/data/studies/OSD-476" color="#12604a">OSD-476</link>; <link href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE188852" color="#12604a">GEO GSE188852</link><br/>Paul et al. (2022): <link href="https://doi.org/10.1038/s42003-022-03334-8" color="#12604a">10.1038/s42003-022-03334-8</link><br/>Ferl et al. (2015): <link href="https://doi.org/10.1089/ast.2014.1210" color="#12604a">10.1089/ast.2014.1210</link><br/>PUB23: <link href="https://doi.org/10.1016/j.cub.2008.07.085" color="#12604a">10.1016/j.cub.2008.07.085</link>; ERF017: <link href="https://www.ncbi.nlm.nih.gov/gene/838504" color="#12604a">NCBI Gene 838504</link>; JAZ1: <link href="https://doi.org/10.1038/nature05960" color="#12604a">10.1038/nature05960</link>.')
def foot(canvas,doc):
 canvas.setStrokeColor(colors.HexColor('#c7d8cf'));canvas.line(55,43,540,43);canvas.setFont('Helvetica',8);canvas.setFillColor(colors.HexColor('#426052'));canvas.drawString(55,29,'PlantCellTwin • Exploratory reanalysis • 24 Dec 2026');canvas.drawRightString(540,29,str(doc.page))
SimpleDocTemplate(str(pdf),pagesize=A4,rightMargin=55,leftMargin=55,topMargin=43,bottomMargin=57).build(story,onFirstPage=foot,onLaterPages=foot)
