

# ========================

# RIPLpy
import riplpy.collections as _c
import riplpy.db as _db

# ========================

__all__ = ('MassDatabase', )

class MassDatabase(_db.NuclideDatabase):

    def mass_excess(self, n: _c.Nuclide) -> float:
        """Return theoretical mass excess when available, else experimental.

        Mass-model entries expose ``Mth`` while evaluated mass tables expose
        ``Mexp``; both may be dataclass or packet entries.
        """
        entry = self.get(n)
        for field in ('Mth', 'Mexp'):
            value = getattr(entry, field, None)
            if value is None:
                try:
                    value = entry[field]
                except (KeyError, TypeError, AttributeError):
                    pass
            if value is not None:
                return value
        raise ValueError(f"No mass excess available for {n}")
