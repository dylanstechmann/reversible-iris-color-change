#!/usr/bin/env python3
"""Extract article identifiers, methods, and data availability from JATS XML."""
import json
import sys
import xml.etree.ElementTree as ET
from pathlib import Path


def text(element):
    return " ".join("".join(element.itertext()).split())


def main():
    source = Path(sys.argv[1])
    destination = Path(sys.argv[2])
    root = ET.parse(source).getroot()
    identifiers = {}
    for node in root.findall(".//article-id"):
        identifiers[node.attrib.get("pub-id-type", "unknown")] = text(node)
    selected = []
    wanted_titles = {
        "characterization of the native adult human iris",
        "native adult human iris dissection and dissociation",
        "single-cell rna sequencing",
        "data availability",
    }
    for section in root.findall(".//sec"):
        title_node = section.find("title")
        title = text(title_node) if title_node is not None else ""
        direct_paragraphs = [text(node) for node in section.findall("p") if text(node)]
        if title.lower() in wanted_titles or any("GSE297613" in paragraph for paragraph in direct_paragraphs):
            selected.append({"section": title, "paragraphs": direct_paragraphs})
    report = {
        "source_xml": str(source),
        "article_title": text(root.find(".//article-title")),
        "identifiers": identifiers,
        "sections": selected,
    }
    destination.write_text(json.dumps(report, indent=2, ensure_ascii=False) + "\n")
    print(json.dumps({"sections": [item["section"] for item in selected],
                      "destination": str(destination)}, ensure_ascii=False))


if __name__ == "__main__":
    main()
