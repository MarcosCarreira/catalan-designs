"""Read Litsey's repository files as text, directly from a zip archive of the repository at
commit 65cfcc216b2fd8a6c52f84a8ea41fb654b11eddb (6 November 2026, mu(G) <= 295).  Nothing is extracted or run.

The archive is looked for, in this order: the environment variable LITSEY_ZIP; a file
catalan-irrationality-measure-*.zip in this folder; ../../Litsey/catalan-irrationality-measure-65cfcc2....zip.
Download: https://github.com/slitsey/catalan-irrationality-measure/archive/65cfcc216b2fd8a6c52f84a8ea41fb654b11eddb.zip"""
import os, glob, zipfile
HERE = os.path.dirname(os.path.abspath(__file__))
def _find():
    if os.environ.get('LITSEY_ZIP'): return os.environ['LITSEY_ZIP']
    c = sorted(glob.glob(os.path.join(HERE, 'catalan-irrationality-measure-*.zip')))
    if c: return c[0]
    return os.path.normpath(os.path.join(HERE, '..', '..', 'Litsey', 'catalan-irrationality-measure-65cfcc216b2fd8a6c52f84a8ea41fb654b11eddb.zip'))
_z = None; _top = None
def read(rel):
    """rel: path inside the repository, e.g. 'CatalanMeasure/GenD/Signed/RouteI/Literals.lean'"""
    global _z, _top
    if _z is None:
        _z = zipfile.ZipFile(_find()); _top = _z.namelist()[0].split('/')[0] + '/'
    return _z.read(_top + rel).decode('utf-8')
def names():
    read('CatalanMeasure.lean'); return [n[len(_top):] for n in _z.namelist()]
