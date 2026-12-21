"""Rebuild labels using a local workbook and a private run-to-material mapping."""
import argparse
import csv
import re
import zipfile
import xml.etree.ElementTree as ET
from collections import Counter
from pathlib import Path

labels = {'Sh':'Cultivar','So':'Officinarum','Ss':'Wild','Srob':'Srob'}
aliases = {'YT-07-913_Yue-gan48':'YT-07-913','YT-55_YT-99-66':'YT-55','YT-60_YT-03-393':'YT-60'}

def key(text):
    return re.sub('[^a-z0-9]', '', text.lower())

def extract(path):
    with zipfile.ZipFile(path) as f:
        sheets = ET.fromstring(f.read("xl/workbook.xml")).findall(".//{*}sheet")
        sheet = next(s for s in sheets if s.get("name") == "Data S5")
        rid = sheet.get("{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id")
        rels = ET.fromstring(f.read("xl/_rels/workbook.xml.rels"))
        target = next(s.get("Target") for s in rels if s.get("Id") == rid)
        text = ET.fromstring(f.read("xl/sharedStrings.xml"))
        strings = ["".join(t.text or "" for t in i.findall(".//{*}t")) for i in text]
        data = ET.fromstring(f.read(target.lstrip("/") if target.startswith("/") else "xl/"+target))
        lookup = {}
        for row in data.findall(".//{*}row"):
            number = int(row.get("r"))
            fields = {}
            for cell in row:
                value = cell.findtext("{*}v")
                if value is not None:
                    fields[cell.get("r")[0]] = (strings[int(value)] if cell.get("t") == "s" else value).strip()
            if number == 3:
                assert fields["A"] == "Sample ID" and fields["B"] == "Genetic Background"
            if number > 3 and fields:
                name = fields["A"]
                assert key(name) and key(name) not in lookup
                lookup[key(name)] = (number,name,fields["B"])
        assert len(lookup) == 417
        return lookup

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("workbook",type=Path)
    parser.add_argument("metadata",type=Path,help="TSV with IID, Material, Previous (short code)")
    parser.add_argument("output",type=Path)
    args = parser.parse_args()
    lookup = extract(args.workbook)
    records = []
    seen = set()
    with args.metadata.open(encoding="utf-8-sig") as f:
        for row in csv.DictReader(f,delimiter="\t"):
            material, previous = row["Material"], row["Previous"]
            name = aliases.get(material,material)
            number,matched,group = lookup.get(key(name),("", "", previous))
            how = "unresolved_keep"
            if number:
                assert number not in seen
                seen.add(number)
                how = "alias" if name != material else ("exact" if name == matched else "normalized")
            assert group in labels and (group == previous or how == "exact")
            records.append((row["IID"],previous,group,how,number,int(group != previous)))
    assert len(records) == len({r[0] for r in records}) == 390
    assert Counter(r[2] for r in records) == {"Sh":237,"So":49,"Ss":103,"Srob":1}
    assert sum(r[-1] for r in records) == 21
    args.output.mkdir(parents=True,exist_ok=False)
    with (args.output/"crosswalk.tsv").open("w") as f:
        writer = csv.writer(f,delimiter="\t",lineterminator="\n")
        writer.writerow("IID Group Match S5Row".split())
        writer.writerows((r[0],r[2],r[3],r[4] or 'NA') for r in records)
    with (args.output/"Population.list").open("w") as f:
        print("IID\tGroup",file=f)
        for row in records:
            print(row[0],labels[row[2]],sep="\t",file=f)

if __name__ == "__main__":
    main()
