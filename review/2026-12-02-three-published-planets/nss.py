"""Check source IDs in the official Gaia orbit tables with bounded ESA CDN reads."""
import json
from cdn import CDN,IDS,RangeFile,HERE,SRC,cache,log
import pyarrow.parquet as pq
import pyarrow.compute as pc
def main():
    results={}
    previous=HERE.parent/"2026-12-02-hd25311b-independent/sources"
    for dataset,idcols in [("NssTwoBodyOrbit",["source_id"]),("NssMultipleOrbits",["source_id"]),("NssResolvedPair",["source_id","source_id_secondary"]),("GaiaSourceEnvironment",["source_id","parent_source_id"])]:
        folder=("Source_environment/" if dataset=="GaiaSourceEnvironment" else "Non-single_stars/")+dataset
        if dataset in ["NssResolvedPair","GaiaSourceEnvironment"]:
            manifest=previous/("resolved_manifest.txt" if dataset=="NssResolvedPair" else "environment_manifest.txt")
        else:
            cache(dataset+"_manifest.txt",CDN+folder+"/_data_file_sizes.txt")
            manifest=SRC/(dataset+"_manifest.txt")
        if not manifest.exists(): continue
        table={}
        for sid in IDS:
            h=sid>>35
            region=format(h>>24,"X")+"".join(str((h>>(2*k))&3) for k in reversed(range(12)))
            rows=[];paths=0
            for line in manifest.read_text().splitlines():
                path,sz=line.split()
                segments=path.split("region=")
                if len(segments)>1 and not region.startswith(segments[1].split("/")[0]): continue
                paths+=1
                url=CDN+folder+"/"+path.removeprefix("./")
                pf=pq.ParquetFile(RangeFile(url,int(sz)))
                names=pf.schema_arrow.names
                cols=[k for k in names if k in set(idcols)|{"source_id1","source_id2","source_id_1","source_id_2","other_source_id"}]
                assert set(idcols)<=set(cols)
                for i in range(pf.num_row_groups):
                    g=pf.metadata.row_group(i)
                    relevant=[]
                    for k in cols:
                        s=g.column(pf.schema.names.index(k)).statistics
                        if s is None or s.min is None or s.min<=sid<=s.max:relevant.append(k)
                    mask=None
                    for k in relevant:
                        col=pf.read_row_group(i,columns=[k],use_threads=False)[k]
                        test=pc.fill_null(pc.equal(col,sid),False)
                        mask=test if mask is None else pc.or_(mask,test)
                    if mask is None or not pc.any(mask).as_py():continue
                    fields=[k for k in names if k in cols+["ra","dec","parallax","phot_g_mean_mag","period","nss_solution_type","matched"]]
                    data={k:pf.read_row_group(i,columns=[k],use_threads=False)[k].filter(mask).to_pylist() for k in fields}
                    rows+= [dict(zip(fields,r)) for r in zip(*data.values())]
            table[str(sid)]=dict(shards=paths,matches=rows)
        results[dataset]=table
        out=SRC/(dataset+"_matches.json");out.write_text(json.dumps(table,indent=2)+"\n")
        log(out,CDN+folder+"/","Exact IDs in source ranges and matching primary, secondary or parent columns as applicable")
        print(dataset,[(k,len(v["matches"])) for k,v in table.items()],flush=True)
if __name__=="__main__":main()
