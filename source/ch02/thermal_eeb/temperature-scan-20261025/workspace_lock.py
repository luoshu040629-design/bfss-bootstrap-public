"""Coordinate independent local workers without duplicate preparation or solves."""
import atexit,json,os,time,uuid
from pathlib import Path
import psutil


def acquire(directory,kind):
    path=Path(directory)/f'.{kind}.lock.json';pid=os.getpid();token=uuid.uuid4().hex
    owner=dict(pid=pid,created=psutil.Process(pid).create_time(),token=token)
    while True:
        try:
            with path.open('x') as f:json.dump(owner,f)
            break
        except FileExistsError:
            try:
                prior=json.loads(path.read_text());process=psutil.Process(prior['pid'])
                alive=abs(process.create_time()-prior['created'])<.01 and process.is_running()
            except (psutil.NoSuchProcess,KeyError):alive=False
            except (ValueError,OSError):time.sleep(.5);continue
            if alive:time.sleep(3);continue
            try:path.unlink()
            except FileNotFoundError:pass
    def release():
        try:
            if json.loads(path.read_text()).get('token')==token:path.unlink()
        except (OSError,ValueError):pass
    atexit.register(release)
