"""GeneticsGym: benchmark, compare and decompose missense variant effect predictors."""

__version__ = "0.2.0"

_API = ("bench", "compare", "multiverse", "multiverse_combine", "decompose", "ascertainment", "explain", "report",
        "chives_train", "chives_lomo", "render_figures", "rerun", "load_spec", "configure")


def __getattr__(name):
    if name in _API:
        from geneticsgym import api

        return getattr(api, name)
    raise AttributeError(name)


__all__ = ["__version__", *_API]
