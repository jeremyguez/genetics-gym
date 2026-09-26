"""GeneticsGym: benchmark, compare and decompose missense variant effect predictors."""

__version__ = "0.1.0"

_API = ("bench", "compare", "decompose", "explain", "report", "chives_train", "configure")


def __getattr__(name):
    if name in _API:
        from geneticsgym import api

        return getattr(api, name)
    raise AttributeError(name)


__all__ = ["__version__", *_API]
