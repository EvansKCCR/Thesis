"""Resolve declared branch artifacts from an isolated run or a direct stage path."""

import json
from pathlib import Path

from pipeline_paths import resource_path


BRANCHES = ('target', 'calibration', 'validation')
STAGES = {
    'handoff': 'handoff',
    'annotation': 'annotation',
    'downstream': 'downstream',
    'panel': 'downstream/panel',
    'orthology': 'downstream/orthology',
    'evolutionary_benchmark': 'downstream/benchmark',
    'audit': 'downstream/final',
}


def resolve_artifact(value, kind, branch=None):
    """Consult the run contract. Never select a peer just because it finished first."""
    path = resource_path(Path(value)).resolve()
    marker = 'recovery.json' if kind == 'downstream' else 'workflow_manifest.json'
    if path.name == marker:
        path = path.parent
    stage = Path(STAGES[kind])
    for root in (path, *path.parents):
        relative = path.relative_to(root)
        root_stage = relative in (Path('.'), stage)
        embedded = relative.parts[0] if relative.parts and relative.parts[0] in BRANCHES else None
        if not root_stage and embedded is None:
            continue
        contract = root / 'run_contract.json'
        if not contract.is_file():
            continue
        data = json.loads(contract.read_text(encoding='utf-8'))
        if data.get('mode') not in ('target', 'validation') or not isinstance(data.get('datasets'), dict):
            continue
        available = [name for name in BRANCHES if name in data['datasets']]
        if embedded and branch and embedded != branch:
            raise ValueError(f'{path} belongs to branch {embedded}; --branch requested {branch}')
        chosen = embedded or branch or (available[0] if len(available) == 1 else None)
        if chosen is None:
            names = ', '.join(available) or 'none'
            raise ValueError(f'Select --branch for {root}. Configured branches: {names}. '
                             f'The {kind} checkpoint is at {root}/BRANCH/{stage}/{marker}')
        if chosen not in available:
            raise ValueError(f'Branch {chosen} is unavailable in {root}. Configured branches: {", ".join(available)}')
        expected = root / chosen / stage
        if kind == 'downstream' and path == root / chosen / 'annotation':
            return expected, chosen
        if embedded and path not in (root / chosen, expected):
            # A downstream directory can shorthand for its own panel or results.
            if path != root / chosen / 'downstream' or stage.parts[0] != 'downstream':
                # Preserve explicitly supplied standalone stage artifacts under the branch.
                if (path / marker).is_file() and path.name != 'downstream':
                    return path, chosen
                raise ValueError(f'Expected {kind} at {expected}/{marker}; supplied {path}')
        return expected, chosen
    return path, None


def branch_artifacts(root, branch):
    """List published files for navigation, including handoffs in paused runs."""
    paths = {
        'branch log': 'branch.log',
        'branch status': 'branch_status.json',
        'sequence manifest': 'inputs/sequence_manifest.tsv',
        'handoff manifest': 'handoff/workflow_manifest.json',
        'external candidates': 'handoff/external_candidates.faa',
        'annotation manifest': 'annotation/workflow_manifest.json',
        'recovery checkpoint': 'downstream/recovery.json',
        'orthology manifest': 'downstream/orthology/workflow_manifest.json',
        'benchmark summary': 'downstream/benchmark/summary.json',
        'audit manifest': 'downstream/final/workflow_manifest.json',
        'Stage 2 audit': 'downstream/final/Stage_2_output.xlsx',
        'report': 'reports/validation_review.html' if branch == 'validation' else 'reports/report.html',
    }
    return {label: f'{branch}/{relative}' for label, relative in paths.items()
            if (root / branch / relative).is_file()}
