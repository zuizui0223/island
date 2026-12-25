"""Species-treatment candidates from public-domain-labelled BHL OCR, no raw text output.
Names are validated against the independently recovered Wang source name universe;
unknown headings break attribution. Not a taxonomic synonym resolver."""
import csv, gzip, hashlib, re, unicodedata, collections
def namehash(s):return hashlib.sha256(" ".join(unicodedata.normalize("NFKC",s).split()).lower().encode()).hexdigest()
HEADING=re.compile(r"(?m)^[ \t]*(?P<num>\d{1,3}[.)]\s*)?(?P<genus>[A-Z][a-zA-Z-]{1,}|[A-Z]\.?)[ \t]+(?P<epithet>[a-z][a-z-]{2,})\b")
AUTHOR=re.compile(r"^\s*(?:\(?[A-Z][a-zA-Z-]{0,18}\.?(?=\s*[,.;:)]|\s+(?:ex|in)\b)|\(?[A-Z]\.\))")
FLOWER=r"(?:flowers?|petals?|corolla|perianth|flor(?:es|ibus|um|is|e)?|coroll[a-z]*|petal[a-z]*|fleurs?|p[eé]tales)"
COLOR={"white":r"white|whitish|alb(?:us|a|um|i|ae|is|os|as)","yellow_orange":r"yellow|yellowish|orange|lut(?:eus|ea|eum|ei|eae|eis)|flav(?:us|a|um|i|ae)","blue_purple":r"blue|bluish|purple|purplish|violet|caerule(?:us|a|um|i|ae)|purpure(?:us|a|um|i|ae)","red_pink":r"red|reddish|pink|rose|rubr(?:us|a|um|i|ae)|rose(?:us|a|um|i|ae)","green_brown_inconspicuous":r"green|brown|greenish|brownish|virid(?:is|es|e|ia)"}
SYMMETRY={"actinomorphic":r"actinomorphic|radially sym(?:metric|metrical)|actinomorph(?:us|a|um)","zygomorphic":r"zygomorphic|bilaterally sym(?:metric|metrical)|zygomorph(?:us|a|um)"}
FORM={"bell_campanulate":r"campanulate|bell[- ]shaped|campanulat(?:us|a|um)","tubular":r"tubular|tubul(?:osus|osa|osum)","funnel_trumpet":r"funnel[- ]shaped|infundibuliform","urn_urceolate":r"urceolate|urn[- ]shaped","salverform":r"salverform|salver[- ]shaped","bilabiate":r"bilabiate|two[- ]lipped","papilionaceous":r"papilionaceous"}
# Explicit local adjective relation only, not arbitrary page co-occurrence.
JOIN=r"\s*(?:[,=:]\s*)?(?:(?:is|are|usually|sometimes|mostly|pale|deep|light|bright|very|rather)\s+){0,3}"
def extract(text):
 text=" ".join(text.split());result=set()
 for trait,d in [("flower_primary_color",COLOR),("floral_symmetry",SYMMETRY),("floral_form",FORM)]:
  for state,pat in d.items():
   for m in re.finditer(r"\b(?:"+FLOWER+r")\b"+JOIN+r"(?:"+pat+r")\b|\b(?:"+pat+r")\b"+JOIN+r"(?:"+FLOWER+r")\b",text,re.I):
    pre=text[max(0,m.start()-28):m.start()]
    if not re.search(r"\b(?:not|never|without|non|nec)\s*$",pre,re.I):result.add((trait,state))
 # Tube length only: physical measurement distinct from categorical depth.
 for m in re.finditer(r"\b(?:corolla\s+tube|floral\s+tube|tube\s+of\s+(?:the\s+)?corolla)\b\s*(?:[,=:]\s*)?(?:length\s+|is\s+)?(\d+(?:\.\d+)?)\s*(?:[-–]\s*(\d+(?:\.\d+)?)\s*)?(mm|cm)\b",text,re.I):
  lo=float(m[1]);hi=float(m[2] or m[1]);factor=10 if m[3].lower()=="cm" else 1
  if 0<lo<=hi<=1000:result.add(("corolla_tube_length_mm",f"{lo*factor:g}:{hi*factor:g}"))
 return sorted(result)
def segments(text,known):
 text=unicodedata.normalize("NFKC",text).replace("\r\n","\n").replace("\r","\n")
 # Preserve OCR line breaks. No across-page attribution or inferred synonymy.
 boundaries=[];active_genus=None
 for m in HEADING.finditer(text):
  g,e=m["genus"],m["epithet"];tail=text[m.end():m.end()+50]
  explicit=len(g.rstrip("."))>1
  if explicit:
   full=g+" "+e
  elif active_genus and active_genus[0].upper()==g[0].upper():
   full=active_genus+" "+e
  else:full=""
  match=bool(full and namehash(full) in known)
  heading_syntax=bool(m["num"] or AUTHOR.match(tail))
  if match:
   boundaries.append((m.start(),m.end(),namehash(full),"full" if explicit else "abbreviated"))
   if explicit:active_genus=g
  elif heading_syntax:
   boundaries.append((m.start(),m.end(),None,"unresolved"))
   active_genus=None
 out=[];counts=collections.Counter()
 for i,(a,b,nh,kind) in enumerate(boundaries):
  counts[kind]+=1
  if nh is None:continue
  end=boundaries[i+1][0] if i+1<len(boundaries) else len(text)
  body=text[b:end]
  # Large, boundary-poor segments are not confidently attributable.
  if len(body)>4500:counts["oversize"]+=1;continue
  for trait,state in extract(body):out.append((nh,trait,state,kind))
 return sorted(set(out)),dict(counts)
def tests():
 known={namehash("Rosa canina"),namehash("Rosa rubiginosa"),namehash("Lilium album")}
 text="1. Rosa canina L.\nFlowers white. Corolla tube 5–7 mm.\n2. R. rubiginosa L.\nFlowers pink; corolla campanulate.\n3. Unknown species L.\nFlowers yellow.\n4. Lilium album L.\nFlowers zygomorphic."
 rows,c=segments(text,known);rows=set(rows)
 assert (namehash("Rosa canina"),"flower_primary_color","white","full") in rows
 assert (namehash("Rosa canina"),"corolla_tube_length_mm","5:7","full") in rows
 assert (namehash("Rosa rubiginosa"),"flower_primary_color","red_pink","abbreviated") in rows
 assert not any(x[2]=="yellow_orange" for x in rows)
 assert (namehash("Lilium album"),"floral_symmetry","zygomorphic","full") in rows
 assert extract("Leaves white. Flowers not pink.")==[]
if __name__=="__main__":tests();print("Synthetic boundary, attribution, negation and measurement tests passed.")
