# /// script
# requires-python = ">=3.13"
# dependencies = []
# ///
"""Print a manifest of the proof scripts, finite input certificates and selected arguments."""
from pathlib import Path
import hashlib,sys
groups=[
('odd + even 128+', 'bridge_integer.py bridge_polynomial.py bridge_slots.py'),
('even 6-14', 'verify_even.py verify_sine.py sine6.json sine8.json sine10.json sine12.json sine14.json'),
('even 16+', 'sign_constants.py box_tail.py finite_box.py'),
('even 16-126', 'plain_verify.py plain_chain.jsonl secant_angles.json secant_inputs.py secant_filter.py secant_words.py near_improve.py secant_matrix.py secant_root.py'),
('even 128+', 'verify_bootstrap.py near_check.py frozen_verify.py frozen_curve.py'),
('main arguments', 'SATURATION.md SINE.md BRIDGE.md BOX.md CONE.md FROZEN.md SECANT.md'),
('common identities + value', 'CORE.md ROOT.md'),
('reproduction', 'proof_manifest.py proof_replay.py'),
]
def fingerprint(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()
if __name__=='__main__':
    if not __debug__:raise RuntimeError("Assertions required")
    if len(sys.argv)==2:
        lines=Path(sys.argv[1]).read_text(encoding="utf-8-sig").splitlines()
        assert len(lines)==sum(len(g.split()) for _,g in groups)
        for row,(scope,name)in zip(lines,((s,f) for s,g in groups for f in g.split())):
            h,source,k=row.split('\t')
            assert h==fingerprint(Path(name)) and source==name and k==scope,name
        print('all',len(lines),'files match')
    else:
        for scope,group in groups:
            for name in group.split():
                print(fingerprint(Path(name)),name,scope,sep='\t')
