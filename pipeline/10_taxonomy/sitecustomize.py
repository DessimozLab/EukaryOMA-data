# Loaded through PYTHONPATH by publish/export.py: logs every file a Python process opens for reading, every SQLite
# database it opens and every host it resolves (EUKFIG_AUDIT_DIR/open_<pid>.tsv). The input inventory of the figures.
import os, sys
_LOG = os.environ.get("EUKFIG_AUDIT_DIR")
if _LOG:
    _f = open(os.path.join(_LOG, f"open_{os.getpid()}.tsv"), "a", buffering=1)
    _seen = set()
    _skip = ("/site-packages/", "/lib/python3", "/.matplotlib", "/fontlist", "/dev/", "/proc/", ".pyc", "/__pycache__/",
             "/anaconda3/pkgs", "/etc/", "/System/", "/usr/")
    def _hook(event, args):
        if event == "sqlite3.connect" and args:
            _f.write(f"{' '.join(sys.argv[:1]) if getattr(sys, 'argv', None) else '?'}\tSQLITE:{os.fsdecode(args[0])}\n")
            return
        if event == "subprocess.Popen" and args:
            h = f"EXEC:{os.path.basename(os.fsdecode(args[0]))}"
            if h not in _seen:
                _seen.add(h)
                _f.write(f"{' '.join(sys.argv[:1]) if getattr(sys, 'argv', None) else '?'}\t{h}\n")
            return
        if event == "socket.getaddrinfo" and args:
            h = f"NET:{args[0]}"
            if h not in _seen:
                _seen.add(h)
                _f.write(f"{' '.join(sys.argv[:1]) if getattr(sys, 'argv', None) else '?'}\t{h}\n")
            return
        if event == "open" and args and isinstance(args[0], (str, bytes, os.PathLike)):
            mode = args[1] if len(args) > 1 and isinstance(args[1], str) else "r"
            if "w" in mode or "a" in mode or "x" in mode:
                return
            p = os.fsdecode(args[0])
            if any(s in p for s in _skip):
                return
            ap = os.path.abspath(p)
            if ap in _seen:
                return
            _seen.add(ap)
            _f.write(f"{' '.join(sys.argv[:1]) if getattr(sys, 'argv', None) else '?'}\t{ap}\n")
    sys.addaudithook(_hook)
