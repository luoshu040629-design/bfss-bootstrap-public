"""Prepare the sparse exact level8 chart, then continue the unchanged workflow."""
import json
import os
import sys
import time
import traceback
from pathlib import Path
from cluster_runtime import RUN,child_run,save


def main():
    cfg=json.loads((RUN/'lane-config.json').read_text())
    while True:
        memory=dict(line.split(':',1) for line in Path('/proc/meminfo').read_text().splitlines())
        available=int(memory['MemAvailable'].split()[0])*1024
        if available>=64*2**30:break
        save('grid-status.json',dict(stage='waiting for 64 GiB host memory before exact geometry',available_bytes=available))
        time.sleep(15)
    geometry=Path(cfg['geometry_lane']); source=Path(json.loads((geometry/'geometry-config.json').read_text())['source_model'])
    target=geometry/'degree10-endpoint'/source.name
    if not (source/'model.json').exists():
        save('grid-status.json',dict(stage='reusing native PSD sources and rebuilding exact time equations'))
        child_run([sys.executable,'-u',str(geometry/'retime_source.py')],'retime-source.log',170000)
    save('grid-status.json',dict(stage='preparing sparse native chart with the same fixed initial state',time=cfg['points'][0]['time']))
    if not (target/'sparse-chart-audit.json').exists():
        child_run([sys.executable,'-u',str(geometry/'prepare_sparse_geometry.py')],'sparse-chart.log',170000)
    if not (target/'outer/reduced/manifest.json').exists():
        save('grid-status.json',dict(stage='exact matrix and joint kernel reduction in sparse coordinates'))
        child_run([sys.executable,'-u',str(geometry/'reduce_pencils.py'),str(target/'outer')],'sparse-kernels.log',170000)
    os.execv(sys.executable,[sys.executable,'-u',str(RUN/'fourpoint_pipeline.py'),str(RUN)])


if __name__=='__main__':
    try:main()
    except Exception:
        save('grid-failure.json',dict(traceback=traceback.format_exc()))
        raise
