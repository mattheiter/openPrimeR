#!/usr/bin/env python3
"""Fetch open-access full text of each study paper from Europe PMC (when available) into a scratch dir."""
import csv, json, re, sys, time, urllib.parse, urllib.request, os
out = sys.argv[1]
H = {'User-Agent': 'openPrimeR-benchmark-research'}
def get(u):
    return urllib.request.urlopen(urllib.request.Request(u, headers=H), timeout=60).read()
res = open(os.path.join(out, 'index.tsv'), 'w')
for l in open('study_links.tsv'):
    s, link, _ = l.rstrip('\n').split('\t')
    link = urllib.parse.unquote(link.replace('​', '').strip())
    m = re.search(r'(10\.\d{4,}/\S+)', link)
    doi = m.group(1).strip() if m else ''
    pmcid = ''; title = ''; pmid=''
    try:
        j = json.loads(get('https://www.ebi.ac.uk/europepmc/webservices/rest/search?format=json&query=DOI:%22' + urllib.parse.quote(doi) + '%22&resultType=core'))
        r = j['resultList']['result']
        if r:
            pmcid = r[0].get('pmcid', ''); title = r[0].get('title', ''); pmid = r[0].get('pmid','')
            if r[0].get('isOpenAccess') != 'Y' and not pmcid: pmcid = ''
    except Exception as e:
        title = 'ERR ' + str(e)
    got = 0
    if pmcid:
        try:
            x = get('https://www.ebi.ac.uk/europepmc/webservices/rest/%s/fullTextXML' % pmcid)
            open(os.path.join(out, s + '.xml'), 'wb').write(x); got = len(x)
        except Exception as e:
            got = 0
    res.write('\t'.join([s, doi, pmid, pmcid, str(got), title]) + '\n'); res.flush()
    time.sleep(0.5)
