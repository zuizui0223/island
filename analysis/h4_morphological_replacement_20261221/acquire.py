import concurrent.futures,hashlib,io,json,pathlib,zipfile
import requests,pandas as pd,pyreadr
out=pathlib.Path("morph_sources");out.mkdir(exist_ok=True)
jobs={
"keasar.csv":("https://zenodo.org/api/records/17157828/files/Flower_trait_lookup.csv/content","sha256","c785c94dff5a4b1aaa8e0fba767f9985cb1ea1608f565c1af17e698f21c7261e"),
"keasar_units.R":("https://zenodo.org/api/records/17157828/files/Flower_shape_and_nectar_pollen_rewards_V5.R/content","md5","73405584049dbe3ae3413b0adc81bb8e"),
"flores.zip":("https://zenodo.org/records/6963646/files/Data.zip?download=1","sha256","2576f823ef1e74851b6adcf7721be2269c9fb8768e8828ed977a0f01fdb9ade4"),
"tropical.csv":("https://raw.githubusercontent.com/kilian-fru/tropTongue-analysis/c256af02996c477ce37cdc7db021775115cd4851/03_final_data/mean_traits.csv","git","4eca5bf24ee93ab832375025c1d53c9751a754fe"),
"body.rdata":("https://raw.githubusercontent.com/liamkendall/pollimetry/5234bba4373342c907d393e78768e929d98617b8/data/pollimetry_dataset.rdata","git","51ae9e1467ab033043588166fcfc8d42d49b5462"),
"tongue.rdata":("https://raw.githubusercontent.com/liamkendall/pollimetry/5234bba4373342c907d393e78768e929d98617b8/data/tongue_dataset.rdata","git","55d1f0fd72217cb99884c7afd44ba187654e1a1b"),
"cariveau.xlsx":("https://journals.plos.org/plosone/article/file?id=10.1371/journal.pone.0151482.s003&type=supplementary",None,None),
"melin.xlsx":("https://journals.plos.org/plosone/article/file?id=10.1371/journal.pone.0217839.s005&type=supplementary",None,None),
"eupolltrait.zip":("https://zenodo.org/records/18032357/files/pollinator_traits_bees_hoverflies_repository.zip?download=1","md5","7a50cc03e2c5a287e663dc5d029f8026"),
"skippers.xml":("https://www.ebi.ac.uk/europepmc/webservices/rest/PMC4412924/fullTextXML",None,None)}
def download(item):
    name,(url,algo,expected)=item
    try:
        r=requests.get(url,timeout=(12,55));r.raise_for_status();b=r.content
        if len(b)>30_000_000:raise ValueError("size cap")
        if algo=="git":h=hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()
        elif algo:h=hashlib.new(algo,b).hexdigest()
        else:h=None
        if expected and h!=expected:raise ValueError("checksum mismatch")
        if b[:200].lower().find(b"<html")>=0:raise ValueError("HTML response")
        path=out/name;path.write_bytes(b)
        rep={"bytes":len(b),"sha256":hashlib.sha256(b).hexdigest(),"url":url}
        if name.endswith(".rdata"):
            z=pyreadr.read_r(str(path));rep["tables"]={}
            for key,t in z.items():
                t.to_csv(out/(name.split(".")[0]+".csv"),index=False)
                rep["tables"][key]={"shape":list(t.shape),"columns":list(t.columns),"first_rows":t.head(2).fillna("").astype(str).values.tolist()}
        elif name.endswith(".xlsx"):
            z=pd.read_excel(path,sheet_name=None,header=None)
            rep["tables"]={k:{"shape":list(v.shape),"first_rows":v.head(5).fillna("").astype(str).values.tolist()} for k,v in z.items()}
        elif name.endswith(".zip"):
            with zipfile.ZipFile(path) as z:rep["files"]=z.namelist()
        return name,rep
    except Exception as e:return name,{"error":str(e)}
with concurrent.futures.ThreadPoolExecutor(max_workers=8) as pool:
    report=dict(pool.map(download,jobs.items()))
(out/"audit.json").write_text(json.dumps(report,indent=2,ensure_ascii=False));print(json.dumps(report,ensure_ascii=False)[:16000])
if not any("bytes" in x for x in report.values()):raise SystemExit("No source acquired")
