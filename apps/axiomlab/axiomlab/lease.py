"""OS-released file lock: one server owns a given database at a time."""
from pathlib import Path
import os


class DatabaseLease:
    def __init__(self,path):
        lock=Path(str(Path(path).resolve())+'.lock')
        lock.parent.mkdir(parents=True,exist_ok=True)
        self.file=open(lock,'a+b')
        try:
            if os.name=='nt':
                import msvcrt
                self.file.seek(0,2)
                if self.file.tell()==0:self.file.write(b'0');self.file.flush()
                self.file.seek(0);msvcrt.locking(self.file.fileno(),msvcrt.LK_NBLCK,1)
            else:
                import fcntl
                fcntl.flock(self.file.fileno(),fcntl.LOCK_EX|fcntl.LOCK_NB)
        except OSError as exc:
            self.file.close()
            raise ValueError('Another server owns this database. Use a different --db or stop the other server.') from exc
    def close(self):self.file.close()

