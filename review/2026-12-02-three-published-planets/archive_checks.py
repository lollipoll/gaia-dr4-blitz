"""Additional primary-source checks by coordinates and Hipparcos identifier."""
from fetch import SRC,cache,VIZ

for hip in [30729,13394,98723]:
    name=f"H{hip:06d}.d"
    url=f"https://anonftp.cosmos.esa.int/pub/HIPPARCOS_PUBLIC_DATA/ResRec_JavaTool_2014/{name[:4]}/{name}"
    cache(name,url)
for hd,ra,dec in [(45665,96.8361004,-33.114012),(17591,43.0950534,63.4097931),(189987,300.7719465,-6.288018)]:
    cache(f"kiefer_{hd}.tsv",VIZ,{"-source":"J/A+A/702/A77/tableb1","-c":f"{ra} {dec}","-c.rs":"20","-out":"**","-out.max":"10"})
cache("int4_02.html","https://crf.usno.navy.mil/data_products/WDS/int4/int4_02.html")
