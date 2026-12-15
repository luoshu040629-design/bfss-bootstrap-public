"""Run the replayed sparse bilinear parser on node-local scratch only."""
import os
os.environ.pop('WARD_OUTPUT_ROOT',None)
from high_ward_vertex_bootstrap import main
if __name__=='__main__':main()
