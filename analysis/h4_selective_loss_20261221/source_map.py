import csv,gzip,json,math,hashlib
from osgeo import ogr
from pathlib import Path
def build(polygons,tdwg,out):
    g=ogr.Open(tdwg)
    layer=g.GetLayer()
    regions=[]
    for feat in layer:
        geo=feat.GetGeometryRef().Clone()
        if not geo.IsValid():geo=geo.MakeValid()
        regions.append((feat.GetField('LEVEL3_COD'),geo,geo.GetEnvelope()))
    def overlap(a,b):
        return not (a[1]<b[0] or b[1]<a[0] or a[3]<b[2] or b[3]<a[2])
    rows=[]
    with gzip.open(polygons,'rt') as f:
        for row in csv.DictReader(f):
            src=ogr.CreateGeometryFromWkt(row['mainland'])
            if not src.IsValid():src=src.MakeValid()
            if src.IsEmpty():continue
            env=src.GetEnvelope()
            vals=[]
            for code,geo,box in regions:
                if not overlap(env,box):continue
                a=src.Intersection(geo)
                if a is None or a.IsEmpty():continue
                area=a.GetArea()*math.cos(math.radians(a.Centroid().GetY()))
                if area>0:vals.append((code,area))
            total=sum(w for k,w in vals)
            area=src.GetArea()*math.cos(math.radians(src.Centroid().GetY()))
            if total<=0 or total/max(area,1e-9)<.8:continue
            rows.append({'id':row['id'],'codes':'|'.join(sorted({k for k,w in vals if w/total>=.01})),'assigned':total/max(area,1e-9)})
    with open(out,'w') as f:
        writer=csv.DictWriter(f,fieldnames=['id','codes','assigned']);writer.writeheader();writer.writerows(rows)
    print('source mapping cells',len(rows))
if __name__=='__main__':
    import sys
    build(*sys.argv[1:])
