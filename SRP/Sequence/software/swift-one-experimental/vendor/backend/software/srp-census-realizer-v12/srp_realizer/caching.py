"""Bounded memoization for reusable exact geometric decisions."""
from collections import OrderedDict
from collections.abc import MutableMapping


class BoundedCache(MutableMapping):
    """A small least-recently-used map; eviction changes cost, never decisions."""
    def __init__(self, maxsize):
        if maxsize < 1:
            raise ValueError('A cache must retain at least one entry')
        self._items = OrderedDict()
        self.maxsize = maxsize

    def __getitem__(self, key):
        value = self._items[key]
        self._items.move_to_end(key)
        return value

    def __setitem__(self, key, value):
        self._items[key] = value
        self._items.move_to_end(key)
        if len(self._items) > self.maxsize:
            self._items.popitem(last=False)

    def __delitem__(self, key):
        del self._items[key]

    def __iter__(self):
        return iter(self._items)

    def __len__(self):
        return len(self._items)

    def clear(self):
        self._items.clear()
