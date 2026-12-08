"""Fetch only public, checksum-pinned data; execute no downloaded code."""
import argparse
from pathlib import Path
import urllib.request
from g2t.independent.core import file_hash
from g2t.independent.human import ARCHIVE_SHA256, SOURCE
from g2t.independent.canine import SHA256, URL


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root",type=Path,default=Path("work/independent_validation_20261123"))
    args=p.parse_args();args.root.mkdir(parents=True,exist_ok=True)
    for name,url,sha,cap in (("improve_data.zip",SOURCE,ARCHIVE_SHA256,120_000_000),
                             ("canine_00104_supplement.zip",URL,SHA256,2_000_000)):
        dest=args.root/name
        if not dest.exists():
            partial=args.root/(name+'.partial')
            req=urllib.request.Request(url,headers={"User-Agent":"G2T-public-validation/1"})
            try:
                with urllib.request.urlopen(req,timeout=45) as response,partial.open('xb') as stream:
                    total=0
                    for chunk in iter(lambda:response.read(1024*1024),b''):
                        total+=len(chunk)
                        if total>cap:raise ValueError('download size cap exceeded')
                        stream.write(chunk)
                if file_hash(partial)!=sha:raise ValueError('public source changed: checksum mismatch')
                partial.rename(dest)
            except Exception:
                # Keep failed bytes for inspection, never use as a dataset.
                raise
        if file_hash(dest)!=sha:raise ValueError('existing source checksum mismatch')
        print(name,sha,dest.stat().st_size)


if __name__=='__main__':main()
