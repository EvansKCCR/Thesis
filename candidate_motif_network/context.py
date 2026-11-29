"""Coordinate-aware tests. Coordinates are one-based and inclusive."""
import re


def intervals(text, symbol):
    return [(m.start()+1, m.end()) for m in re.finditer(re.escape(symbol)+'+', text)]


def validate(rule, sequence, topology, start, end, domains):
    checks = {}
    region = rule['sequence_region'].lower()
    if start:
        checks['coordinates'] = 'pass' if 1 <= start <= end <= len(sequence) else 'fail'
        if topology:
            segment = topology[start-1:end]
            checks['outside_membrane_signal'] = 'fail' if set(segment)&set('MBS') else 'pass'
        else:
            checks['outside_membrane_signal'] = 'unknown'
        if any(t in region for t in ('cytoplasm', 'intracellular', 'cytosolic', 'beta tail')):
            checks['cytoplasmic'] = ('pass' if set(topology[start-1:end])=={'I'} else 'fail') if topology else 'unknown'
        if 'extracellular' in region:
            checks['extracellular'] = ('pass' if set(topology[start-1:end])=={'O'} else 'fail') if topology else 'unknown'
        if 'tail' in region and ('integrin' in region or rule['rule_id'].startswith('ITG')):
            tm = intervals(topology, 'M') if topology else []
            checks['after_single_tm'] = ('pass' if len(tm)==1 and start>tm[0][1] else 'fail') if topology else 'unknown'
        if rule['rule_id']=='ITGB_NXXY_DIST':
            proximal=[m.end() for m in re.finditer('NP.[YF]', sequence[:start-1])
                      if topology and set(topology[m.start():m.end()])=={'I'}]
            checks['distal_to_proximal'] = 'pass' if proximal else 'unknown'
        if rule['rule_id']=='CORT_NTA_DDW':
            checks['nta_window'] = 'pass' if end<=60 else 'fail'
        if rule['feature_type'] in ('ACTIVE_SITE','COMPOSITE_ACTIVE_SITE'):
            checks['within_domain'] = 'pass' if any(d['start']<=start<=end<=d['end'] for d in domains) else 'unknown'
    # Free-text atlas criteria are retained for review, never treated as executed code.
    checks['atlas_validation_requirements'] = 'unknown'
    return checks


def confidence(checks, weights=None):
    weights = weights or {}
    values=list(checks.values())
    known=[v for v in values if v in ('pass','fail')]
    total=sum(weights.get(k,1.0) for k,v in checks.items() if v in ('pass','fail'))
    score=sum(weights.get(k,1.0) for k,v in checks.items() if v=='pass')/total if total else None
    coverage=len(known)/len(values) if values else 0
    required=[v for k,v in checks.items() if not k.startswith('optional_')]
    required_known=[v for v in required if v in ('pass','fail')]
    tier=('Unsupported' if 'fail' in required else 'Not evaluated' if not required_known else
          'High confidence' if 'unknown' not in required else 'Provisional')
    return tier, score, coverage
