#!/usr/bin/env python3
"""Validate nucleic-acid FASTA records and summarize sequence composition."""
import argparse, json, sys
from collections import Counter
from pathlib import Path

DNA=set("ACGTRYSWKMBDHVN")
RNA=set("ACGURYSWKMBDHVN")
def inspect(path, alphabet="dna"):
    allowed={"dna":DNA,"rna":RNA,"mixed":DNA|RNA}[alphabet]
    records=[]; issues=[]; header=None; seq=[]; seen=set()
    def finish():
        nonlocal header,seq
        if header is None: return
        ident=header.split()[0] if header.split() else ""
        sequence="".join(seq).upper()
        if not ident: issues.append("record has an empty identifier")
        if ident in seen: issues.append(f"duplicate identifier: {ident}")
        seen.add(ident)
        if not sequence: issues.append(f"{ident or '(unnamed)'}: empty sequence")
        invalid=sorted(set(sequence)-allowed)
        if invalid: issues.append(f"{ident or '(unnamed)'}: invalid symbols {''.join(invalid)}")
        gc=round((sequence.count("G")+sequence.count("C"))*100/len(sequence),2) if sequence else 0
        records.append({"id":ident,"length":len(sequence),"gc_percent":gc,"ambiguous_bases":sum(c not in "ACGTU" for c in sequence)})
        header=None; seq=[]
    for line_no,line in enumerate(Path(path).read_text(encoding="utf-8-sig").splitlines(),1):
        line=line.strip()
        if not line: continue
        if line.startswith(">"):
            finish(); header=line[1:].strip()
        elif header is None:
            issues.append(f"line {line_no}: sequence data appears before first FASTA header")
        else:
            seq.append("".join(line.split()))
    finish()
    if not records: issues.append("no FASTA records found")
    return {"alphabet":alphabet,"record_count":len(records),"total_bases":sum(r["length"] for r in records),
            "records":records,"issues":issues,"ok":not issues}

def self_test():
    import tempfile
    sample=">alpha sample\nACGT\nGGNN\n>beta\nUUAC\n"
    with tempfile.NamedTemporaryFile(mode="w",suffix=".fa") as f:
        f.write(sample); f.flush(); r=inspect(f.name,"mixed")
    assert r["record_count"]==2 and r["total_bases"]==12 and r["records"][0]["gc_percent"]==75.0 and r["ok"]
    print("self-test: PASS")

def main():
    ap=argparse.ArgumentParser(description=__doc__); ap.add_argument("file",nargs="?"); ap.add_argument("--alphabet",choices=("dna","rna","mixed"),default="dna")
    ap.add_argument("--json",action="store_true"); ap.add_argument("--self-test",action="store_true"); a=ap.parse_args()
    if a.self_test: self_test(); return
    if not a.file: ap.error("provide a FASTA file or use --self-test")
    try: r=inspect(a.file,a.alphabet)
    except OSError as e: print(f"fasta-check: error: {e}",file=sys.stderr); raise SystemExit(2)
    if a.json: print(json.dumps(r,indent=2))
    else:
        print(f"{r['record_count']} records · {r['total_bases']:,} bases · alphabet={r['alphabet']}")
        for x in r["records"]: print(f"{x['id'][:28]:28} length={x['length']:>8} GC={x['gc_percent']:>6}%")
        for issue in r["issues"]: print("WARN:",issue)
if __name__=="__main__": main()
