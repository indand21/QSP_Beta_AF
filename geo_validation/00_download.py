"""
Download the public GEO inputs of the transcriptomic reanalysis into raw/.

Series matrices (GSE41177, GSE79768, GSE115574, GSE62871), the GPL570 and GPL17077
platform tables, and the GSE62871 submitter-normalised matrix. Files already present
are skipped. The 16 GSE62871 feature-extraction files are fetched by 01_audit.py.
raw/ is not version-controlled (about 140 MB).

Run from any directory:  python 00_download.py
"""
import os
import urllib.request

HERE = os.path.dirname(os.path.abspath(__file__))
RAW = os.path.join(HERE, "raw")
GEO = "https://ftp.ncbi.nlm.nih.gov/geo/series"
ACC = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={}&targ=self&form=text&view=data"

FILES = {
    "GSE41177_series_matrix.txt.gz": f"{GEO}/GSE41nnn/GSE41177/matrix/GSE41177_series_matrix.txt.gz",
    "GSE79768_series_matrix.txt.gz": f"{GEO}/GSE79nnn/GSE79768/matrix/GSE79768_series_matrix.txt.gz",
    "GSE115574_series_matrix.txt.gz": f"{GEO}/GSE115nnn/GSE115574/matrix/GSE115574_series_matrix.txt.gz",
    "GSE62871_series_matrix.txt.gz": f"{GEO}/GSE62nnn/GSE62871/matrix/GSE62871_series_matrix.txt.gz",
    "GSE62871_Normalized_data.txt.gz": f"{GEO}/GSE62nnn/GSE62871/suppl/GSE62871_Normalized_data.txt.gz",
    "GPL570_table.txt": ACC.format("GPL570"),
    "GPL17077_table.txt": ACC.format("GPL17077"),
}


def fetch(url, path):
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(req, timeout=300) as r, open(path + ".part", "wb") as f:
        while True:
            block = r.read(1 << 20)
            if not block:
                break
            f.write(block)
    os.replace(path + ".part", path)


if __name__ == "__main__":
    os.makedirs(RAW, exist_ok=True)
    for name, url in FILES.items():
        path = os.path.join(RAW, name)
        if os.path.exists(path):
            print(f"present     {name}")
            continue
        print(f"downloading {name}")
        fetch(url, path)
    print(f"inputs in {RAW}")
