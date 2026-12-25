from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyArrowPatch
import fitz
P=Path(__file__).resolve().parent; O=P.parent/'MAIN_FIGURES'
plt.rcParams.update({'font.family':'Liberation Sans','font.size':8,'pdf.fonttype':42})
ink='#253440'; blue='#416780'; teal='#19786e'; orange='#a76020'; grey='#6d777d'
def setup(w,h):
 f=plt.figure(figsize=(w/25.4,h/25.4)); a=f.add_axes([0,0,1,1]); a.set_xlim(0,w);a.set_ylim(h,0);a.axis('off');return f,a
def text(a,x,y,s,sz=8,b=False,ha='left',c=ink):
 a.text(x,y,s,ha=ha,va='center',fontsize=sz,fontweight='bold' if b else 'normal',color=c,linespacing=1.17)
def box(a,x,y,w,h,s,fc='white',ec=grey,sz=7.6,b=False):
 a.add_patch(Rectangle((x,y),w,h,facecolor=fc,edgecolor=ec,lw=.7))
 text(a,x+w/2,y+h/2,s,sz,b,'center')
def line(a,*pts,c=grey,arrow=True):
 for (x,y),(X,Y) in zip(pts[:-2],pts[1:-1]):a.plot([x,X],[y,Y],color=c,lw=.75,solid_capstyle='butt')
 (x,y),(X,Y)=pts[-2:];a.add_patch(FancyArrowPatch((x,y),(X,Y),arrowstyle='-|>' if arrow else '-',mutation_scale=7,color=c,lw=.75,shrinkA=0,shrinkB=0))
def save(f,fn):
 f.savefig(O/(fn+'.pdf'),metadata={'Author':'','Title':fn});f.savefig(O/(fn+'.png'),dpi=450);plt.close(f)
def band(a,x,y,w,h,s,c):
 a.add_patch(Rectangle((x,y),w,h,facecolor='#f5f7f8',edgecolor='none'));text(a,x+1.5,y+2.8,s,8.2,True,c=c)
# Figure 1: scope maps plus actual data construction and analytic joins.
f,a=setup(175,185)
text(a,4,4,'(a) Recorded island floras',10,True)
text(a,91,4,'(b) Pollen-addition experiments',10,True)
text(a,44,39,'4,379 floras; 8,264 geographic units',8,True,'center')
text(a,130,39,'2,969 records; 1,248 sites',8,True,'center')

for i,(label,col) in enumerate(zip(['N midlat.','N high lat.','Tropics','S extra.'],['#426c9e','#795b96','#15776e','#b16b24'])):
 text(a,5+20*i,43,'●',7,False,c=col);text(a,8+20*i,43,label,6.8) 
text(a,94,43,'●',7,c=grey);text(a,97,43,'996 continental',7);text(a,132,43,'▲',7,c=orange);text(a,135,43,'252 positive distance',7)
text(a,4,49,'(c) From sources to analysis-ready data',10,True)
band(a,4,53,100,7,'Trait database construction',teal)
band(a,109,53,62,7,'Spatial and external data',blue)
# trait lane with real distinctions
box(a,4,62,47,12,'Floras, literature and\nstructured trait databases','#f5f7f8')
box(a,56,62,48,12,'Cached flora / literature text;\nLLM-assisted extraction','#f5f7f8')
box(a,4,79,47,15,'Structured joins and\nrule-based source extraction')
box(a,56,79,48,15,'Frozen species-direct text → LLM\nJSONL + exact quotation\n(source-backed lane)',sz=7.1)
line(a,(27.5,74),(27.5,79));line(a,(80,74),(80,79))
box(a,4,99,100,11,'Taxonomy + ontology harmonisation; source lineage, conflicts and evidence tier', '#ecf5f2',teal,7.7)
line(a,(27.5,94),(27.5,99));line(a,(80,94),(80,99))
box(a,4,115,48,12,'Direct: species-level High/Medium\nretained for sensitivity and H3b','#ecf5f2',teal,7.2)
box(a,56,115,48,12,'Validated-Low: genus × trait rules\n65,015 cells; unknowns retained','#f7f4ee',grey,7.2)
line(a,(28,110),(28,115));line(a,(80,110),(80,115))
box(a,4,132,100,12,'Database 1.0: 106,295 species × 3 evidence axes\n222,688 / 318,885 resolved cells (69.83%)','#ecf5f2',teal,8.0,True)
line(a,(28,127),(28,132));line(a,(80,127),(80,132))
box(a,109,62,62,12,'GBIF: 103 downloads\n1,039,757 island–species pairs','#f0f4f8',blue)
box(a,109,79,62,15,'GSHHG polygons + WorldClim PCs\nCorrected distance, area and climate','#f0f4f8',blue,7.3)
box(a,109,99,62,14,'Accepted name / island ID joins\n4,379-flora analytical union','#f0f4f8',blue,7.5,True)
line(a,(140,74),(140,76),(173,76),(173,105),(171,105));line(a,(140,94),(140,99))
box(a,109,118,30,13,'GloPL\n919 publications','#f0f4f8',blue)
box(a,142,118,29,13,'Native bees\n225 matched units','#f0f4f8',blue)
box(a,109,135,62,9,'Island × species × trait join','#ecf5f2',teal,7.8,True)
line(a,(104,138),(109,138));line(a,(140,113),(140,115),(140,134),(140,135))
# outputs with branch connectors, distinct joins indicated in labels
text(a,4,150,'(d) Analysis inputs and response variables',10,True)
xs=[4,46.5,89,131.5]; w=39.5
for x,title,body,c,fc in zip(xs,['H1 · Fig. 2','H2 · Figs. 3–4','H3 · Fig. 5','H4 · Fig. 6'],['Island × trait counts\n7 binary responses\nIsolation + covariates','Island × trait scores\nAccess | assurance\nDepth × symmetry','GloPL experiments\nH3a: distance\nH3b: Direct species scores','Bee × island join\nShallow/open prevalence\nRichness | distance, SC'],[teal,orange,blue,grey],['#ecf5f2','#faf2e7','#f0f4f8','#f4f4f4']):
 box(a,x,157,w,24,body,fc,c,7.2);text(a,x+w/2,160,title,8,True,'center',c)
 # move body down via text replacement
 a.texts[-2].set_position((x+w/2,170.8))
# Shared analytical matrix feeds H1/H2 and matches external experiments/bee data.
# Orthogonal routing; model-specific join keys are indicated in the boxes.
line(a,(140,144),(140,147),(24,147),arrow=False)
for x in [23.75,66.25,151.25]:
 line(a,(140 if x==151.25 else x,147),(x,147),(x,157))
# Keep heading outside the connectors.
for t in a.texts:
 if t.get_text().startswith('(d)'):t.set_position((4,153));t.set_text('(d) Analysis-specific joins')
# move model boxes down 2 mm to leave room? heading overlaps arrows, use label at far left above rail instead.
for t in a.texts:
 if t.get_text().startswith('(d)'):t.set_position((4,146));t.set_fontsize(8.2)
# rail starts at x24 and overlaps label; remove heading, label in caption.
for t in list(a.texts):
 if t.get_text().startswith('(d)'):t.remove()
# External sources connect by separate line around matrix. Explicitly show H3 and H4 source joins.
line(a,(124,131),(124,132),(106,132),(106,150),(108.75,150),(108.75,157),c=blue)
line(a,(93,144),(93,150),(108.75,150),c=teal,arrow=False)
line(a,(156.5,131),(156.5,133),(172,133),(172,150),(151.25,150),(151.25,157),c=grey)
f.savefig(O/'skeleton.pdf');plt.close(f)
d=fitz.open(O/'skeleton.pdf');src=fitz.open(P/'archived_map_source.pdf');p=d[0];W,H=p.rect.width,p.rect.height
for i,clip in enumerate([fitz.Rect(37,53,316,192),fitz.Rect(37,211,316,352)]):
 p.show_pdf_page(fitz.Rect((4+87*i)/175*W,7/185*H,(84+87*i)/175*W,36/185*H),src,0,clip=clip,keep_proportion=True)
d.set_metadata({'title':'Global scope and data construction','author':''});d.save(O/'Figure_1.pdf',garbage=4,deflate=True);d.close();(O/'skeleton.pdf').unlink()
with fitz.open(O/'Figure_1.pdf') as d:d[0].get_pixmap(matrix=fitz.Matrix(450/72,450/72),alpha=False).save(O/'Figure_1.png')
# Figure S9: detailed source and evidence pipeline, actual schema and independent joins.
f,a=setup(175,185)
text(a,4,4,'(a) Source acquisition, extraction and evidence controls',10,True)
box(a,4,9,49,13,'Structured datasets\nsource-specific adapters','#f5f7f8')
box(a,63,9,49,13,'Floras / monographs / literature\ncached species descriptions','#f5f7f8')
box(a,122,9,49,13,'Historical ChatGPT species batches\nand model-only completion','#f7f4ee')
box(a,4,28,49,14,'Taxon match + field mapping\nreported candidate rows')
box(a,63,28,49,14,'Species-direct source chunks\ngap-only packets; SHA-256')
box(a,122,28,49,14,'Unfrozen context / model-only\nnot direct without source evidence')
for x in [28.5,87.5,146.5]:line(a,(x,22),(x,28))
box(a,63,48,49,13,'LLM: versioned prompt\nallowed ontology values; JSONL','#edf5f2',teal)
line(a,(87.5,42),(87.5,48))
# schema row as field sequence, no fabricated biological record
text(a,4,53,'JSONL fields',8,True)
for j,(l,r) in enumerate([('accepted_species','trait_name'),('standardized_value','source_chunk_id'),('evidence_quote','confidence')]):
 box(a,4,56+j*5,27,5,l,'#f5f7f8',grey,6.2);box(a,31,56+j*5,27,5,r,'white',grey,6.2)
box(a,63,67,49,15,'Validate species, target, value,\nsource chunk, verbatim quote\nand packet/prompt hashes','#edf5f2',teal,7.2)
line(a,(87.5,61),(87.5,67))
box(a,122,67,49,15,'Invalid / unsupported claims\nrejection log or unresolved','#f7f4ee',grey)
line(a,(112,74.5),(122,74.5))
box(a,4,88,108,14,'Merge source-backed candidates, direct evidence and reviewed sources\nRetain provenance; deduplicate source lineages; resolve conflicts','#edf5f2',teal,7.5)
line(a,(28.5,42),(28.5,48),(2,48),(2,95),(4,95));line(a,(87.5,82),(87.5,88))
text(a,146.5,53,'Separate candidate lane;\nnot a source-backed row',7.2,False,'center')
line(a,(146.5,42),(146.5,48))
box(a,4,108,52,13,'Direct species High/Medium\nprioritised', '#edf5f2',teal)
box(a,60,108,52,13,'Validated genus × trait rules\n65,015 Low cells', '#f7f4ee',grey)
line(a,(30,102),(30,108));line(a,(86,102),(86,108))
line(a,(112,95),(146.5,95),(146.5,108))
box(a,122,108,49,13,'No eligible evidence\nretain unresolved','#f5f7f8')
box(a,4,127,167,13,'Frozen Database 1.0: 106,295 species; 222,688 resolved cells\nColour 82,556 | Structure 91,635 | Reproductive assurance 48,497','#edf5f2',teal,8,True)
for x in [30,86,146.5]:line(a,(x,121),(x,127))
text(a,4,146,'(b) Analysis-specific joins and models',10,True)
for x,head,body,c,fc in zip(xs,['H1','H2','H3a / H3b','H4'],['Island × species\nBinomial counts\nBeta-binomial logit\n4 regions','Island × scores\nConditional access\nPaired depth/symmetry\n4 regions','GloPL sites / species\nLog response ratio\nDistance / Direct scores\nPub. clustered','Bee polygons ≥0.90\nIsland tube counts\n88 N / 115 tropical\nDistance, climate, SC'],[teal,orange,blue,grey],['#ecf5f2','#faf2e7','#f0f4f8','#f4f4f4']):
 box(a,x,153,w,27,body,fc,c,7.2);text(a,x+w/2,156,head,8.5,True,'center',c);a.texts[-2].set_position((x+w/2,168))
save(f,'Figure_S9')
