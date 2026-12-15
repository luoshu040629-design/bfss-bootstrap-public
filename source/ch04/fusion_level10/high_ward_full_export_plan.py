"""Complete-model export partitioning, including every old canary block."""
try:from .high_ward_partial_export_plan import make_groups
except ImportError:
 import importlib.util
 from pathlib import Path
 spec=importlib.util.spec_from_file_location('full_plan_base',Path(__file__).with_name('high_ward_partial_export_plan.py'))
 module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module);make_groups=module.make_groups

def make_full_groups(records,available_nodes):
 assert len(records)==348 and {r['BlockIndex'] for r in records}==set(range(348))
 assert isinstance(available_nodes,int) and available_nodes>0
 return make_groups(records,reused=(),shards=available_nodes)
