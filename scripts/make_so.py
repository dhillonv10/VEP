"""Build src/data/so_graph.tsv from a Sequence Ontology OBO file.

Usage: python3 make_so.py so.obo > src/data/so_graph.tsv

One line per non-obsolete term: name, then the names of its is_a and
part_of parents (the relations Ensembl's ontology closure follows), which
filter_vep's is_child operator walks to find descendant terms.
"""
import sys

terms, cur = {}, None
for line in open(sys.argv[1]):
    line = line.rstrip('\n')
    if line == '[Term]':
        cur = {'parents': []}
        continue
    if line.startswith('[') or cur is None:
        if line.startswith('['):
            cur = None
        continue
    if line.startswith('id: '):
        cur['id'] = line[4:]
        terms[cur['id']] = cur
    elif line.startswith('name: '):
        cur['name'] = line[6:]
    elif line.startswith('is_obsolete: true'):
        cur['obsolete'] = True
    elif line.startswith('is_a: '):
        cur['parents'].append(line[6:].split()[0])
    elif line.startswith('relationship: part_of '):
        cur['parents'].append(line.split()[2])

print('# Sequence Ontology is_a/part_of graph: term<TAB>parent,parent')
for t in sorted(terms.values(), key=lambda t: t.get('name', '')):
    if t.get('obsolete') or 'name' not in t:
        continue
    ps = sorted({terms[p]['name'] for p in t['parents'] if p in terms and 'name' in terms[p]})
    print(t['name'] + '\t' + ','.join(ps))
