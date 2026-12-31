import sys,pathlib,hashlib,json,collections as C,pandas as pd
P=pathlib.Path;raw,roster,work,out=map(P,sys.argv[1:5])
assert hashlib.md5(raw.read_bytes()).hexdigest()=="ed60b0c9f548173b1c92cd4d3e44741f"
d=pd.read_csv(raw,dtype=str).fillna("")
assert set(d.SexSyst)=={"hermaphroditism","monoecy","dioecy"}
names=set(pd.read_csv(roster,usecols=['accepted_species'],dtype=str).accepted_species);assert len(names)==106295
m=C.defaultdict(set);rawnames=C.defaultdict(set);e=[]
for row in d.itertuples():
 n=" ".join(row.Genus_species.split());v=row.SexSyst
 rawnames[n].add(v)
 if n not in names:continue
 m[n].add(v)
 e.append(dict(species=n,trait="wang_grouped_sexual_system",state=v,doi="10.5061/dryad.s1rn8pk7n",source_row=int(row.Index)+2))
(work/"wang_sex_extended.json").write_text(json.dumps(e))
receipt={"source_doi":"10.5061/dryad.s1rn8pk7n","source_md5":"ed60b0c9f548173b1c92cd4d3e44741f","source_rows":len(d),"source_unique_names":len(rawnames),"source_conflicting_names":sum(len(v)>1 for v in rawnames.values()),"matched_rows":len(e),"matched_fixed_species":len(m),"matched_unambiguous_species":sum(len(v)==1 for v in m.values()),"matched_conflicting_species":sum(len(v)>1 for v in m.values()),"unambiguous_groups":dict(C.Counter(next(iter(v)) for v in m.values() if len(v)==1)),"policy":"Published grouped sexual systems: dioecy includes gynodioecy, androdioecy and polygamodioecy, monoecy includes mixed flower types. No deduction of SI, autonomous self-pollination or mating rates; separate extended trait."}
(out/"wang_sex_matched_receipt.json").write_text(json.dumps(receipt,indent=2));print(receipt)
# Compare source-supported original reproductive axis and distinct extension, without changing historical coverage.
axis=pd.read_csv(roster,dtype=str).fillna("")
blank=set(axis[(axis.axis=="reproductive_assurance")&(axis.quality=="")].accepted_species)
gift=json.loads((work/"gift_reproductive_extended.json").read_text())
gift_sex={a['species'] for a in gift if a['trait']=='gift_sexual_system'}
gift_self={a['species'] for a in gift if a['trait']=='gift_self_fertilization'}
sex_names={n for n,v in m.items() if len(v)==1}
combined=sex_names|gift_sex|gift_self
extra={"wang_unambiguous_species":len(sex_names),"gift_self_fertilization_species":len(gift_self),"gift_sexual_system_species":len(gift_sex),"unique_species_with_wang_or_gift_auxiliary_evidence":len(combined),"original_reproductive_axis_blank_with_auxiliary_evidence":len(combined&blank),"note":"Auxiliary evidence coverage, not a valid SC/SI or autofertility substitution, and not added to the 3-axis comparable coverage."}
(out/"reproductive_auxiliary_coverage.json").write_text(json.dumps(extra,indent=2));print(extra)
