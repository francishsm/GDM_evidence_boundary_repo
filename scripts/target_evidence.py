import json, urllib.request, ssl, time
ctx=ssl.create_default_context(); ctx.check_hostname=False; ctx.verify_mode=ssl.CERT_NONE
API='https://api.platform.opentargets.org/graphql'
ENS=json.load(open('gene_ensembl.json'))
Q='''query targetEvidence($id:String!){
 target(ensemblId:$id){
  approvedSymbol
  geneticConstraint{constraintType score oe oeLower oeUpper exp obs}
  tractability{label modality value}
  baselineExpression(page:{index:0,size:2000}){count rows{tissueBiosampleFromSource median specificityScore}}
  drugAndClinicalCandidates(page:{index:0,size:100}){count rows{drugName maxClinicalStage clinicalReportCount diseases{diseaseFromSource disease{id name}}}}
  mousePhenotypes(page:{index:0,size:200}){count rows{modelPhenotypeLabel targetInModel}}
  literatureOcurrences(page:{index:0,size:1}){count}
 }
}'''
def q(variables):
    r=urllib.request.Request(API,data=json.dumps({'query':Q,'variables':variables}).encode(),
       headers={'Content-Type':'application/json','User-Agent':'research/1.0'})
    return json.loads(urllib.request.urlopen(r,timeout=180,context=ctx).read())
out={}
for gene,eid in ENS.items():
    print('fetch',gene,flush=True)
    try:
        d=q({'id':eid})['data']['target']
    except Exception as e:
        out[gene]={'error':str(e)[:200]}; continue
    gc={x['constraintType']:x for x in d['geneticConstraint']}
    panc=[x for x in d['baselineExpression']['rows'] if any(k in (x['tissueBiosampleFromSource'] or '').lower() for k in ['pancrea','islet'])]
    drugs=[dict(drugName=x['drugName'],stage=x['maxClinicalStage'],reports=x['clinicalReportCount'],
                diseases=[y['diseaseFromSource'] for y in (x['diseases'] or [])][:5])
           for x in d['drugAndClinicalCandidates']['rows']]
    mouse=[dict(label=x['modelPhenotypeLabel'],target=x['targetInModel']) for x in d['mousePhenotypes']['rows']]
    out[gene]=dict(
      symbol=d['approvedSymbol'],
      lof_oe=gc.get('lof',{}).get('oe'), lof_score=gc.get('lof',{}).get('score'),
      mis_oe=gc.get('mis',{}).get('oe'), mis_score=gc.get('mis',{}).get('score'),
      tractability=[dict(label=x['label'],modality=x['modality'],value=x['value']) for x in d['tractability'] if x['value']],
      pancreas_expression=panc[:12],
      n_drug_candidates=d['drugAndClinicalCandidates']['count'],drugs=drugs,
      n_mouse_phenotypes=d['mousePhenotypes']['count'],
      mouse_phenotypes=mouse[:20],
      n_publications=d['literatureOcurrences']['count'])
    time.sleep(0.3)
json.dump(out,open('target_evidence.json','w'),indent=1)
print('DONE',flush=True)
