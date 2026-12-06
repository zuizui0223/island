// Deterministic Figure 6 renderer from the anonymous aggregate data.
// No fitting or raw inputs. Usage: node render_chapter1_prsb_pollinator_figure.mjs PANELS.json FIGURE.svg [--check]
import { readFileSync, writeFileSync } from "node:fs";

function render(data) {
 const primary=data.panels.filter(p=>p.spec==="primary"&&p.scope==="all_recorded"&&p.status==="fit");
 const by=(region,sc)=>primary.find(p=>p.region===region&&p.sc_conditioned===sc);
 const north="northern_midlatitude",trop="tropical";
 const N=by(north,false),T=by(trop,false),NS=by(north,true),TS=by(trop,true);
 if(primary.length!==4||!N||!T||!NS||!TS)throw Error("Missing primary panels");
 if(N.n!==88||T.n!==115||N.blocks!==25||T.blocks!==45)throw Error("Matched cohort changed");
 const ga=data.genus_accounting.north_mid_all_recorded;
 if(Math.abs(ga.genus_reference+ga.species_loading+ga.residual-N.bee_given_distance.beta)>1e-8)throw Error("Genus slope accounting mismatch");
 const fa=data.original_family_adjusted;
 if(fa.upstream_holm2.north_mid.toFixed(4)!=="0.0240"||fa.upstream_holm2.tropical.toFixed(4)!=="0.0106"||fa.bee_depth_holm14.north_mid.toFixed(4)!=="0.0415"||fa.bee_depth_sc_holm8.north_mid.toFixed(4)!=="0.0487"||fa.bee_depth_holm14.tropical!==1||fa.bee_depth_sc_holm8.tropical!==1||fa.regional_common_support_holm2.unconditioned!==1||fa.regional_common_support_holm2.sc_conditioned!==1)throw Error("Holm labels changed");
 const esc=t=>String(t).replace(/&/g,"&amp;").replace(/</g,"&lt;");
 let svg=`<svg xmlns="http://www.w3.org/2000/svg" width="1080" height="790" viewBox="0 0 1080 790"><title>Matched island bee richness and shallow/open floral tubes</title><desc>Four panels showing pointwise intervals from frozen primary models and genus-reference accounting. No new fits.</desc><rect width="1080" height="790" fill="white"/><style>text{font-family:Arial,sans-serif;fill:#17232e;font-size:14px}.head{font-size:17px;font-weight:bold}.note{font-size:12px;fill:#4c5964}.axis{stroke:#68737d;stroke-width:1}.zero{stroke:#7c8791;stroke-dasharray:4 4}.ci{stroke-width:2;stroke-linecap:round}</style>`;
 const colors=["#126c78","#b66637"];
 const textAt=(x,y,t,cls="",anchor="start")=>`<text x="${x}" y="${y}" class="${cls}" text-anchor="${anchor}">${esc(t)}</text>`;
 function forest(x,y,w,h,label,sub,rows,lo,hi,ticks){
   const left=x+190,right=x+w-24,top=y+83,step=49,axisY=top+rows.length*step+3,scale=v=>left+(v-lo)/(hi-lo)*(right-left);
   svg+=textAt(x+10,y+22,label,"head")+textAt(x+10,y+46,sub,"note");
   svg+=`<line x1="${scale(0)}" y1="${top-21}" x2="${scale(0)}" y2="${axisY}" class="zero"/><line x1="${left}" y1="${axisY}" x2="${right}" y2="${axisY}" class="axis"/>`;
   for(const t of ticks){svg+=`<line x1="${scale(t)}" y1="${axisY}" x2="${scale(t)}" y2="${axisY+5}" class="axis"/>`+textAt(scale(t),axisY+20,t,"note","middle")}
   rows.forEach((r,i)=>{const yy=top+i*step,c=colors[r.c];if(!r.v.interval.every(v=>Number.isFinite(v)&&v>=lo&&v<=hi)||!Number.isFinite(r.v.beta))throw Error("Invalid coefficient/interval");svg+=textAt(x+10,yy-3,r.name)+textAt(x+10,yy+14,r.note??"","note");svg+=`<line x1="${scale(r.v.interval[0])}" y1="${yy}" x2="${scale(r.v.interval[1])}" y2="${yy}" stroke="${c}" class="ci"/><circle cx="${scale(r.v.beta)}" cy="${yy}" r="5" fill="${c}" ${r.open?'stroke="'+c+'" fill-opacity="0.15" stroke-width="2"':""}/>`;});
 }
 forest(16,12,510,330,"A  Isolation and native bee richness","Per local SD log isolation; pointwise 95% CI",[{name:"North midlatitude",note:"n=88 · Holm P=.0240",v:N.upstream,c:0},{name:"Tropical",note:"n=115 · Holm P=.0106",v:T.upstream,c:1}],-.42,.08,[-.4,-.3,-.2,-.1,0]);
 forest(546,12,510,330,"B  Bee richness and shallow/open tubes","Per log10(richness+1); same matched cohorts",[{name:"North midlatitude",note:"Holm P=.0415",v:N.bee_given_distance,c:0},{name:"North + SC",note:"Holm P=.0487",v:NS.bee_given_distance,c:0},{name:"Tropical",note:"Holm P=1",v:T.bee_given_distance,c:1,open:true},{name:"Tropical + SC",note:"Holm P=1",v:TS.bee_given_distance,c:1,open:true}],-.09,.09,[-.08,-.04,0,.04,.08]);
 forest(16,355,510,330,"C  Same-roster isolation–depth slopes","Before and after adding bee richness; pointwise CI",[{name:"North: marginal",note:"P=.911",v:N.distance_without_bee,c:0,open:true},{name:"North: adjusted",note:"P=.568",v:N.distance_with_bee,c:0,open:true},{name:"Tropical: marginal",note:"Nominal P="+T.distance_without_bee.p.toFixed(3),v:T.distance_without_bee,c:1,open:true},{name:"Tropical: adjusted",note:"Nominal P="+T.distance_with_bee.p.toFixed(3),v:T.distance_with_bee,c:1,open:true}],-.07,.07,[-.06,-.03,0,.03,.06]);
 if(N.distance_without_bee.p.toFixed(3)!=="0.911"||N.distance_with_bee.p.toFixed(3)!=="0.568")throw Error("Marginal labels changed");
 const gx=546,gy=355,l=760,r=1032,sc=v=>l+(v+.055)/.07*(r-l);
 svg+=textAt(gx+10,gy+22,"D  Northern genus accounting","head")+textAt(gx+10,gy+46,"Additive slope components; descriptive, not mediation","note");
 const comps=[["Observed slope",N.bee_given_distance.beta],["Genus reference",ga.genus_reference],["Species loading",ga.species_loading],["Residual",ga.residual]];
 svg+=`<line x1="${sc(0)}" y1="419" x2="${sc(0)}" y2="642" class="zero"/><line x1="${l}" y1="642" x2="${r}" y2="642" class="axis"/>`;
 comps.forEach(([name,v],i)=>{let y=440+i*49;svg+=textAt(gx+10,y+5,name)+`<rect x="${Math.min(sc(v),sc(0))}" y="${y-9}" width="${Math.abs(sc(v)-sc(0))}" height="18" rx="2" fill="${i===0?"#17232e":v<0?"#126c78":"#b66637"}"/>`+textAt(gx+10,y+20,v.toFixed(5),"note")});
 for(const t of [-.05,-.025,0])svg+=textAt(sc(t),661,t,"note","middle");
 svg+=textAt(26,722,"Direct northern–tropical bee–depth contrast: Holm P=1 for both variants. Northern marginal and bee-adjusted depth slopes are unsupported.","note");
 svg+=textAt(26,746,"Richness is not measured pollen transfer; source gradient is previously published. All panels are retrospective.","note");
 svg+=textAt(26,770,"Source: matched-link aggregate and genus accounting (Appendix S14). No new fit.","note")+"</svg>";
 return svg;
}

const [input, output, mode] = process.argv.slice(2);
if (!input || !output || (mode && mode !== "--check")) throw Error("Usage: INPUT OUTPUT [--check]");
const svg = render(JSON.parse(readFileSync(input, "utf8")));
if (mode === "--check") {
  if (readFileSync(output, "utf8") !== svg) throw Error("SVG byte mismatch");
  console.log("Figure 6 exact SVG replay passed");
} else writeFileSync(output, svg, "utf8");
