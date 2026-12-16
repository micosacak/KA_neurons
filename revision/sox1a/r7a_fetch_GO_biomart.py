"""Download the GO annotations used by r7_GO_enrichment_dotplot.py.

Ensembl BioMart, dataset drerio_gene_ensembl (Ensembl release 116 was used for the paper), protein-coding genes,
attributes external_gene_name, go_id, name_1006, namespace_1003. Writes revision_data/drerio_GO_ensembl.tsv in the top folder of the code package.
Results can differ slightly with a later Ensembl release.
"""
import os, urllib.parse, urllib.request

QUERY = """<?xml version="1.0" encoding="UTF-8"?><!DOCTYPE Query><Query virtualSchemaName="default" formatter="TSV"
 header="1" uniqueRows="1" datasetConfigVersion="0.6"><Dataset name="drerio_gene_ensembl" interface="default">
<Filter name="biotype" value="protein_coding"/><Attribute name="external_gene_name"/><Attribute name="go_id"/>
<Attribute name="name_1006"/><Attribute name="namespace_1003"/></Dataset></Query>"""
URL = os.environ.get("BIOMART_URL", "https://www.ensembl.org/biomart/martservice")
ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))   # top folder of this code package
os.makedirs(os.path.join(ROOT, "revision_data"), exist_ok=True)
data = urllib.request.urlopen(URL + "?query=" + urllib.parse.quote(QUERY.replace("\n", "")), timeout=600).read()
open(os.path.join(ROOT, "revision_data", "drerio_GO_ensembl.tsv"), "wb").write(data)
print("rows:", data.count(b"\n") - 1)
