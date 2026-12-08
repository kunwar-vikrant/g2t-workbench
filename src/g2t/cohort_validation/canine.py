"""Dog-linked pooled-antigen assays, explicitly ineligible as peptide labels."""
from html.parser import HTMLParser
from pathlib import Path
import xml.etree.ElementTree as ET

from ..independent.core import file_hash,write_new
from .data import eligibility


class Text(HTMLParser):
    def __init__(self):super().__init__();self.values=[]
    def handle_data(self,value):self.values.append(value)


def audit(cspg4_html,aav_xml,output):
    parsed=Text();parsed.feed(Path(cspg4_html).read_text());text=' '.join(parsed.values)
    if 'In the 7 dogs (#2, #3, #4, #7, #8, #10, #11)' not in text or 'response in 2 dogs (#2 and #7)' not in text:
        raise ValueError('canine CSPG4 source text does not match reviewed Results; never use a challenge page')
    assayed={2,3,4,7,8,10,11};positive={2,7}
    records=[]
    for i in range(1,15):
        r={'record_id':f'riccardo2014-dog-{i:02d}','patient':f'Riccardo2014:dog{i}',
           'study':'Riccardo-CCR-2014-CSPG4','species':'canine',
           'unit':'antigen_pool_set','endpoint':'postvaccination_pool_ifng_response',
           'antigen':'canine CSPG4','peptide':None,'molecule':None,
           'assay':'IFN-gamma ELISpot after antigen-pulsed dendritic-cell restimulation',
           'assayed_in_this_context':i in assayed,'label':i in positive if i in assayed else None,
           'label_definition':'detectable post-vaccination response in the stated DC-restimulated assay, not a general immunogenicity or treatment-benefit label'}
        r['peptide_model_eligibility']=eligibility(r,species='canine');records.append(r)
    root=ET.parse(aav_xml).getroot()
    paragraphs={e.get('id'):' '.join(e.itertext()) for e in root.iter('p') if e.get('id')}
    checks={'p0045':'6 out of 8','p0095':'Only one dog (A002)'}
    for key,term in checks.items():
        if term not in paragraphs.get(key,''):raise ValueError('AAV source section changed')
    table=next(e for e in root.iter('table-wrap') if e.get('id')=='tbl1')
    clinical=[]
    for tr in table.iter('tr'):
        cells=[' '.join(e.itertext()) for e in tr if e.tag in {'td','th'}]
        # The dose column spans five/three rows; only the first row of each
        # group contains that extra cell. Never shift the clinical fields.
        if cells and cells[0].startswith(('Low dose','High dose')):cells=cells[1:]
        if cells and cells[0] in {'A001','A002','A003','A004','AA05','AA06','AA07','AA08'}:
            clinical.append({'patient':'Ghersa2026:'+cells[0],'age_years':float(cells[1]),
                'breed':cells[2],'sex_neuter':cells[3],'weight_kg':float(cells[4]),
                'stage':cells[6], 'species':'canine','unit':'multi_antigen_pool_panel',
                'endpoint':'pool_ifng_response_any_measured_timepoint',
                'antigens':['GP100','tyrosinase','TRP-1'],'label':None,'label_ambiguous':True,
                'peptide':None,'molecule':None})
    if len(clinical)!=8:raise ValueError('expected eight linked AAV trial participants')
    for r in clinical:r['peptide_model_eligibility']=eligibility(r,species='canine')
    result={'cspg4':{'publication':'https://doi.org/10.1158/1078-0432.CCR-13-3042',
        'source':'https://pmc.ncbi.nlm.nih.gov/articles/PMC8656093/', 'source_sha256':file_hash(cspg4_html),
        'records':records,'participants':14,'assayed_in_dc_restimulation_context':7,
        'detectable_response':2,'nondetectable_response':5,'unassayed_in_context':7,
        'qualification':'real dog-linked cancer T-cell evidence, pooled whole-antigen context; not a mutant-peptide/DLA training or validation set'},
        'aav_melanoma':{'publication':'https://doi.org/10.1016/j.omton.2026.201282',
            'source':'https://www.ebi.ac.uk/europepmc/webservices/rest/PMC13380433/fullTextXML',
            'source_sha256':file_hash(aav_xml),'participants':8,'records':clinical,
            'conflicting_source_claims':[{'section':'p0045','reported_responders':6,'denominator':8},
                {'section':'p0095','reported_responders':7,'denominator':8,'reported_nonresponder':'A002'},
                {'section':'discussion','reported_scope':'increase against at least one antigen for each dog; inconsistent with A002 statement'}],
            'data_availability':'raw data and materials available upon request, not supplied as public machine-readable per-dog assay table',
            'qualification':'linked clinical table and pooled-antigen assay protocol recovered; label ambiguity blocks model fitting'},
        'canine_peptide_model_training_eligible_records':0,
        'no_model_fitted_reason':'no individual mutant/WT peptides, DLA restrictions or matched canine peptide-level tested-negative panel in these sources',
        'clinical_validation':False,'animal_models_applied_to_humans':False,
        'request_template':'canine_data_request.txt; draft only, no messages sent'}
    write_new(output,result)
    return {'dog_linked_participants':22,'cspg4_context_assays':7,'canine_peptide_training_eligible':0,'aav_label_conflicts':True}
