"""Read (and patch) the tables of an omamer database: PyTables first (omamer writes it with PyTables, possibly with
Blosc compression that plain h5py cannot read), h5py otherwise."""


class DB:
    def __init__(self, path, write=False):
        self.kind = None
        try:
            import tables
            self.h = tables.open_file(path, "a" if write else "r")
            self.kind = "tables"
        except ImportError:
            import h5py
            self.h = h5py.File(path, "r+" if write else "r")
            self.kind = "h5py"

    def read(self, name):
        return self.h.get_node(name)[:] if self.kind == "tables" else self.h[name][:]

    def attrs(self):
        if self.kind == "tables":
            a = self.h.root._v_attrs
            return {k: a[k] for k in a._f_list("user")}
        return dict(self.h.attrs)

    def set_column(self, name, col, values):
        if self.kind == "tables":
            node = self.h.get_node(name)
            import numpy as np
            node.modify_column(colname=col, column=np.asarray(values, dtype=node.coldtypes[col]))
        else:
            ds = self.h[name]
            tab = ds[:]
            tab[col] = values
            ds[...] = tab

    def close(self):
        self.h.close()
