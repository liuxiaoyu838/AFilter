"""Read a GraphPad Prism .pzfx project (plain XML) into tables.

    for table in read("file.pzfx"):
        table["title"], table["columns"]  ->  [(name, [values...]), ...]
"""
import re, xml.etree.ElementTree as ET

NS = "{http://graphpad.com/prism/Prism.htm}"

def _text(e):
    return "".join(e.itertext()).strip() if e is not None else ""

def read(path):
    try:
        root = ET.parse(path).getroot()
    except ET.ParseError as e:
        raise ValueError("not parseable XML: %s" % e)
    tables = []
    for t in root.iter(NS + "Table"):
        title = _text(t.find(NS + "Title"))
        cols = []
        for yc in list(t):
            tag = yc.tag.replace(NS, "")
            if tag not in ("XColumn", "YColumn", "RowTitlesColumn", "OneWayColumn"):
                continue
            cname = _text(yc.find(NS + "Title")) or tag
            subs = yc.findall(NS + "Subcolumn")
            if not subs:
                vals = [_text(d) for d in yc.iter(NS + "d")]
                cols.append((cname, vals))
            else:
                for si, sc in enumerate(subs):
                    sname = cname if len(subs) == 1 else "%s|%d" % (cname, si + 1)
                    cols.append((sname, [_text(d) for d in sc.iter(NS + "d")]))
        if cols:
            tables.append(dict(title=title, id=t.get("ID", ""), columns=cols))
    return tables
