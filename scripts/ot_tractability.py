# -*- coding: utf-8 -*-
"""Open Targets GraphQL v4: 11 基因的 tractability 与 safety liability 注释（转化提示，非用药建议）。"""
import urllib.request, json

API = 'https://api.platform.opentargets.org/api/v4/graphql'
gids = json.load(open('/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000/orthocoloc/gene_ensembl.json'))

query = '''query t($id:String!){
  target(ensemblId:$id){
    approvedSymbol
    tractability{ modality label value }
    safetyLiabilities{ event datasource eventId }
  }
}'''

def q(gid):
    req = urllib.request.Request(API, data=json.dumps({'query': query, 'variables': {'id': gid}}).encode(),
                                 headers={'Content-Type': 'application/json', 'User-Agent': 'research/1.0'})
    return json.loads(urllib.request.urlopen(req, timeout=90).read())

out = {}
# 只关注高价值 tractability 模态
KEY_MOD = {'SM', 'AB', 'PR', 'OC', 'NB'}  # small molecule / antibody / protein / other / nuclease
for gene, gid in gids.items():
    try:
        d = q(gid)['data']['target']
        tr = [x for x in (d.get('tractability') or []) if x.get('value') and x.get('modality') in KEY_MOD]
        mods = sorted(set(x['modality'] for x in tr))
        labels = sorted(set(x['label'] for x in tr))
        safety = d.get('safetyLiabilities') or []
        out[gene] = dict(symbol=d['approvedSymbol'], tractable_modalities=mods,
                         tractability_labels=labels[:8], n_safety=len(safety),
                         safety_events=[s.get('event') for s in safety[:4] if s.get('event')])
        print(f"{gene:8s}: modalities={mods} | safety_liabilities={len(safety)}")
    except Exception as e:
        out[gene] = dict(error=str(e))
        print(gene, 'ERR', e)

json.dump(out, open('/root/.codebuddy/artifact/2f8a7d30-9c21-4f0b-1d9f-70e619302000/expansion/ot_tractability_results.json', 'w'), indent=1)
print('saved')
