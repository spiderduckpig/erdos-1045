# /// script
# requires-python = ">=3.13"
# dependencies = ["python-flint"]
# ///
"""Unified 200-bit check of all even-order graph certificates from six through fourteen."""
from verify_sine import arb,verify
if __name__=="__main__":
    for c,cut in [((2,2,2),27066),((1,1,2,2,2),22351),((1,1,2,1,1,2,2),22469),
                  ((1,1,2)*3,25473),((1,1,1,1,2,1,1,2,1,1,2),23588)]:
        verify(f"sine{sum(c)}.json",c,arb(cut)/100000)
