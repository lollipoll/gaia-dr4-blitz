"""Cache explicitly filtered tables from the Harvard VizieR mirror."""
from fetch import SRC, VIZ, cache
import pandas as pd

for out,cat,filtercol,ids in [
    ("harps_updated","J/A+A/683/A125/table4","Target",["HD45665","HD189987","HD17591"]),
    ("hgca","J/ApJS/254/42/catalog","HIP",["30729","98723","13394"]),
    ("kervella","J/A+A/657/A7/tablea1","HIP",["30729","98723","13394"])]:
    pieces=[]
    for ident in ids:
        name=f"{out}_{ident}_all.tsv"
        cache(name,VIZ,{"-source":cat,filtercol:ident,"-out":"**","-out.max":"500"})
        lines=[line.split("\t") for line in (SRC/name).read_text().splitlines() if line.strip() and not line.startswith("#")]
        if len(lines)>3:
            frame=pd.DataFrame(lines[3:],columns=lines[0]).map(str.strip)
            assert set(frame[filtercol])=={ident}
            pieces.append(frame)
    if pieces:
        pd.concat(pieces).to_csv(SRC/(out+".csv"),index=False)
