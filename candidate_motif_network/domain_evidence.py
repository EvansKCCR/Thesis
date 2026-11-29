"""Deterministic CDD screens, preserving specificity and distinct domain loci."""
import math
import re

RANK={'specific':0,'non-specific':1,'superfamily':2}


def hit_key(d):
    return (RANK.get(d['hit_type'],3),d['evalue'],-d.get('bitscore',0),
            d['start'],d['end'],d['accession'],d['name'])


def eligible(ctx, policy):
    return sorted((d for d in ctx.get('domains',[]) if d.get('sequence_verified')
                   and d['hit_type'] in RANK and math.isfinite(d['evalue'])
                   and 0<=d['evalue']<=policy['domain_max_evalue']),key=hit_key)


def matches(pattern, domain):
    return bool(re.search(pattern,domain['name'],re.I) or re.search(pattern,domain['accession'],re.I))


def loci(hits):
    """Alternative models at an overlapping locus cannot count as extra copies.

    Ranked greedy interval selection is deterministic and conservative: even a
    partially overlapping hit cannot add a repeat. Every raw hit remains exported.
    """
    selected=[]
    for d in sorted(hits,key=hit_key):
        if not any(max(d['start'],a['start'])<=min(d['end'],a['end']) for a in selected):
            selected.append(d)
    return sorted(selected,key=lambda d:(d['start'],d['end'],hit_key(d)))


def ordered_chain(groups, index=0, end=0):
    if index==len(groups):return []
    for d in groups[index]:
        if d['start']<=end:continue
        rest=ordered_chain(groups,index+1,d['end'])
        if rest is not None:return [d]+rest
    return None


def screen(ctx, settings, policy):
    patterns=settings.get('domains',[])
    all_hits=eligible(ctx,policy)
    raw=[[d for d in all_hits if matches(p,d)] for p in patterns]
    groups=[loci(g) for g in raw]
    chain=ordered_chain(groups) if groups else None
    matched={ (d['accession'],d['start'],d['end'],d['hit_type']):d for g in raw for d in g }
    # A CDD result table with no candidate rows cannot establish search completion.
    available=bool(ctx.get('domains')) and ctx.get('sequence_verified',False)
    return dict(available=available,patterns=patterns,groups=groups,chain=chain,
                matched=sorted(matched.values(),key=hit_key),
                counts=[len(g) for g in groups],
                tiers=sorted({d['hit_type'] for d in matched.values()},key=RANK.get),
                status='supported' if chain else 'partial_support' if any(groups) else
                       'no_qualifying_match' if patterns and available else 'not_evaluated')
