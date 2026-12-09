// Aggregate-only audit of Article A S16. Requires Node.js; run at repository root.
// Checks reported values against committed aggregate summaries, not protected inputs.
// The same verify function was executed against GitHub readbacks and four tamper cases.
import {readFileSync} from "node:fs";
const paths = {
  "main": "submission/prsb_current/coauthor_review_20261208/MANUSCRIPT.md",
  "si": "submission/prsb_current/coauthor_review_20261208/SUPPLEMENTARY_INFORMATION.md",
  "pair": "research/tropical_paired_assembly_20261208/SUMMARY.json",
  "life": "research/tropical_life_history_20261209/SUMMARY.json",
  "lifeReadme": "research/tropical_life_history_20261209/README.md",
  "dispBridge": "research/tropical_dispersal_floral_bridge_20261208/PANELS_ROUNDED.csv",
  "dispWhole": "research/tropical_whole_flora_dispersal_20261208/PANELS_ROUNDED.csv",
  "dispCommon": "research/tropical_whole_flora_dispersal_20261208/COMMON_MODE_PANELS_ROUNDED.csv",
  "lifePanels": "research/tropical_life_history_20261209/PANELS_ROUNDED.csv"
};
function verify(d){
  function require(ok,message){if(!ok)throw Error(message)}
  function csv(t){const [header,...rows]=t.trim().split(/\r?\n/);const h=header.split(",");return rows.map(line=>{const x=line.split(",");require(x.length===h.length,"CSV width");return Object.fromEntries(h.map((v,i)=>[v,x[i]]))})}
  function unique(rows,f){const a=rows.filter(f);require(a.length===1,"Expected unique source row, got "+a.length);return a[0]}
  function near(v,printed,name){const raw=String(printed).trim().split(/\s/)[0];const number=Number(raw);require(Number.isFinite(number)&&Number.isFinite(+v),name+" not numeric");let tol=0;if(raw.includes(".")){tol=.5*Math.pow(10,-raw.split(".")[1].length)+1e-12}require(Math.abs(+v-number)<=tol,name+" mismatch: "+v+" vs "+number)}
  const pair=JSON.parse(d.pair),life=JSON.parse(d.life),disp=csv(d.dispBridge),whole=csv(d.dispWhole),common=csv(d.dispCommon),lifePanels=csv(d.lifePanels);
  const expected=[];
  const push=(label,n,b,a,z,p,family)=>expected.push({label,n:+n,blocks:+b,baseline:+a,adjusted:+z,change_p:+p,family});
  const pa=pair.analysis;push("Dispersal: depth-specific carrier shares",pa.islands,pa.blocks,pa.models.dispersal_known_reaggregated.beta,pa.adjusted.beta,pa.adjusted_minus_baseline.p,"nominal");
  for(const [scope,label,family] of [["joint","joint annual herb / perennial herb / woody perennial","Holm5"],["woodiness","woodiness-only carrier shares","Holm family"],["life_cycle","life-cycle-only carrier shares","Holm family"]]){const x=unique(life.carriers,v=>v.scope===scope);push("Life history: "+label,x.n,x.blocks,x.before,x.after,x.change_holm,family)}
  for(const scope of ["all_recorded","native_nonendemic"]){
    for(const [mode,name] of [["geo_k5","geographic"],["geo50_climate10","climate"]]){
      const x=unique(disp,v=>v.scope===scope&&v.source_mode===mode);push("Dispersal: nonpaired "+(scope==="all_recorded"?"all-recorded":"native-context")+", "+name+" source",x.islands,x.blocks,x.support_baseline_beta,x.dispersal_adjusted_beta,x.change_holm_p,"Holm4");
    }
    for(const [mode,name,heading] of [["geo","geographic","Geographic"],["climate","climate","Climate"]]){
      const key=scope==="all_recorded"?"broad":"native_context",x=unique(life.bridge,v=>v.scope===key&&v.mode===mode);
      const label=scope==="all_recorded"?"All recorded nonpaired":"Native/nonendemic nonpaired";
      const rx=d.lifeReadme.split("\n").filter(l=>l.startsWith("| "+label+" |")&&l.includes("| "+heading+" |"));
      require(rx.length===1,"Bridge README row absent");const fields=rx[0].split("|").slice(1,-1).map(v=>v.trim());const [n,b]=fields[1].split("/").map(Number);
      require(n===x.n,"Bridge count mismatch");near(x.before,fields[3],"README baseline");near(x.after,fields[4],"README adjusted");near(x.change_holm,fields[5],"README p");
      push("Life history: nonpaired "+(scope==="all_recorded"?"all-recorded":"native-context")+", "+name+" source",x.n,b,x.before,x.after,x.change_holm,"Holm3");
    }
  }
  const si=d.si.split("# Appendix S16.")[1];require(si,"Appendix S16 missing");const rows=si.split("\n").filter(l=>/^\| (Dispersal|Life history):/.test(l)).map(l=>l.split("|").slice(1,-1).map(v=>v.trim()));require(rows.length===12&&expected.length===12,"Expected 12 comparisons");
  const verified=rows.map(fields=>{const x=unique(expected,e=>e.label===fields[0]);const [n,b]=fields[1].split("/").map(Number);require(n===x.n&&b===x.blocks,x.label+" support mismatch");near(x.baseline,fields[2],x.label+" baseline");near(x.adjusted,fields[3],x.label+" adjusted");near(x.change_p,fields[4],x.label+" change p");require(fields[4].endsWith("("+x.family+")"),x.label+" p family");return {...x,reported:fields.slice(1),change:x.adjusted-x.baseline}});
  require(new Set(verified.map(v=>v.label)).size===12,"Duplicate comparison");
  require(verified.every(v=>v.change_p>=.05),"Unsupported changes claim inconsistent");
  const broad=verified.filter(v=>!v.label.includes("native-context"));require(broad.length===8&&broad.every(v=>v.adjusted>0),"Positive adjusted broad slopes claim inconsistent");
  const native=unique(whole,x=>x.mode==="geo_k5"&&x.scope==="native_nonendemic"&&x.cohort==="whole");require(+native.n===91&&+native.blocks===35,"Whole dispersal support");
  const nativeClim=unique(common,x=>x.mode==="geo50_climate10"&&x.scope==="native_nonendemic"&&x.cohort==="whole");require(+nativeClim.n===91,"Common climate support");
  const sourceMeans=[
    {name:"water",pp:100*+native.matched_h,p:+native.mean_holm_h,main:"+10.44",si:"+10.4392",pSI:".000715"},
    {name:"wind",pp:100*+native.matched_an,p:+native.mean_holm_an,main:"−9.23",si:"-9.2252",pSI:"2.6593e-13"},
    {name:"perennial herb geo",pp:100*life.whole.native_perennial_herb_mean[0],p:life.whole.native_perennial_herb_holm[0],main:"−6.03",si:"6.034",pSI:".0004065"},
    {name:"perennial herb climate",pp:100*life.whole.native_perennial_herb_mean[1],p:life.whole.native_perennial_herb_holm[1],main:"−6.02",si:"6.020",pSI:".0002225"},
  ];
  const mp=d.main.split("Separate retrospective tropical comparisons with breadth-matched candidate mainland pools")[1]?.split("\n")[0]??"";require(mp.includes("91 documented native/nonendemic")&&mp.includes("96 common-mask"),"Main support text");
  for(const x of sourceMeans){near(x.pp,x.main.replace("−","-"),x.name+" main pp");near(x.name.startsWith("perennial")?-x.pp:x.pp,x.si,x.name+" SI pp");require(mp.includes(x.main)&&si.includes(x.si)&&x.p<.05&&si.includes(x.pSI),x.name+" source support");}
  near(100*+nativeClim.matched_h,"11.656","Climate water");near(100*+nativeClim.matched_an,"-9.887","Climate wind");require(si.includes("+11.656 and -9.887"),"Climate source values");
  require(life.whole.native_whole_common_n===96&&pair.coverage.parent_species===718&&pair.coverage.known_species===270&&life.coverage.joint===551,"Carrier coverage");
  require(whole.length===16&&whole.every(x=>+x.mean_holm_h<.05&&+x.mean_holm_an<.05&&+x.matched_h>0&&+x.matched_an<0),"Dispersal 16-panel mean family");
  require(whole.every(x=>["z","an","h","au"].every(k=>+x["slope_holm_"+k]>=.05)),"Dispersal gradient family");
  require(disp.length===4&&disp.every(x=>["change_holm_p","wind_holm_p","water_holm_p","autochory_holm_p"].every(k=>+x[k]>=.05)),"Dispersal bridge family");
  require(lifePanels.length===32,"Life form source panel count");
  const per=(rows)=>rows.filter(x=>+x.perennial_herb_mean<0&&+x.perennial_herb_mean_holm_p<.05).length;
  const orig=lifePanels.filter(x=>x.family==="panels"),cm=lifePanels.filter(x=>x.family!=="panels");
  require(orig.length===16&&cm.length===16&&per(orig)===15&&per(cm)===16,"Life form perennial family");
  return {status:"pass",comparisons:verified.length,numeric_fields:verified.length*5,p_family_labels:verified.length,broad_positive_adjusted:8,change_tests_supported:0,whole_dispersal_panels_supported_both:16,whole_dispersal_gradients_supported:0,nonpaired_dispersal_mode_change_tests_supported:0,life_form_perennial_deficit_panels:[15,16],source_means:sourceMeans,rows:verified,scope:"Committed aggregate readback only; no original data, new model fit, human validation, or rights clearance."};
}
const inputs = Object.fromEntries(Object.entries(paths).map(([key,path]) => [key, readFileSync(path,"utf8")]));
console.log(JSON.stringify(verify(inputs),null,2));
