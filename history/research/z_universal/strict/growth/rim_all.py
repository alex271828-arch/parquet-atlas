"""Ordinary census with disk budgets for 3 <= d <= 11, including all reducible maps."""
import charged
import parallel
from rim_search import strengthen


def build(folder):
    parallel.bundle(folder,charged.order)
    charged.require_charged(folder)
    strengthen(folder)


if __name__ == "__main__":
    parallel.main(build,parallel.collect,__doc__)
