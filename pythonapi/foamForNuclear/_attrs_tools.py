from __future__ import annotations

import sys
from typing import get_origin, get_args, Union
from types import UnionType
import attrs as attr
from attrs import validators as v
from functools import partial
from foamForNuclear.common import List, Vector

try:
    from typing import dataclass_transform  # Python 3.11+
except ImportError:
    from typing_extensions import dataclass_transform  # pip install typing_extensions


def _resolve_type(t, cls):
    """Resolve string annotations (PEP 563 / future annotations) to real types."""
    if not isinstance(t, str):
        return t
    modns = sys.modules[cls.__module__].__dict__
    try:
        return eval(t, modns, modns)
    except Exception:
        return None

def auto_type_validator(_cls, fields):
    """
    Field transformer that auto-attaches a type validator to every field:
      - str, int, float, bool                -> instance_of(...)
      - Optional[T] / T | None (PEP 604)     -> optional(instance_of(T))
      - Any other concrete class              -> instance_of(class)
    Skips fields that already have a validator.
    """
    out = []
    for f in fields:
        if f.validator is not None:
            out.append(f); continue

        t = _resolve_type(f.type, _cls)
        if t is None:
            out.append(f); continue

        origin = get_origin(t)
        args   = get_args(t)

        if t in (str, int, float, bool):
            f = f.evolve(validator=v.instance_of(t))
        elif origin in (Union, UnionType):
            # gather all concrete non-None members
            has_None = False
            members = []
            for a in args:
                if a is type(None):          # Optional[…]
                    has_None = True
                    continue
                # Optional: resolve/strip if you use forward refs / Annotated
                # a = _strip_annotated(_resolve_type(a, _cls) or a)
                if isinstance(a, type):
                    members.append(a)
            if members:
                base = v.instance_of(tuple(members) if len(members) > 1 else members[0])
                f = f.evolve(validator=v.optional(base) if has_None else base)
            else:
                print(f"WARNING: No validation on field {f.name}")
        elif isinstance(t, type):        
            f = f.evolve(validator=v.instance_of(t))
        else:
            print(f"WARNING: No validation on field {f.name}")

        out.append(f)
    return out

def _validate_vec3(instance, attr, value):
    if not isinstance(value, (list, List, Vector)):
        raise TypeError(f"{attr.name} must be a list, List or ffn.Vector. Got {type(value).__name__}")
    if len(value) != 3:
        raise ValueError(f"{attr.name} must have length 3, got {len(value)}")
    for i, v in enumerate(value):
        if not isinstance(v, (int, float)):
            raise TypeError(f"{attr.name}[{i}] must be a number, got {type(v).__name__}: {v!r}")

def call_method_on_change(method_name: str, *field_names: str):
    wanted = set(field_names)
    def _hook(self, attribute: attr.Attribute, value):
        if attribute.name in wanted:
            m = getattr(self, method_name, None)
            if m is not None:
                m(value)            # pass NEW value (on_setattr runs before assign)
        return value
    return _hook

def _is_number_when_flag(flag_name: str):
    def _validator(inst, attribute, value):
        if getattr(inst, flag_name):
            if value is None:
                raise ValueError(f"{attribute.name} is required when {flag_name} is True")
            if not isinstance(value, (int, float)):
                raise TypeError(f"{attribute.name} must be int or float when {flag_name} is True")
    return _validator

def _propagate_region_to(inst, value, *child_names: str) -> None:
    """Write `value` to child.region for each child if present."""
    for name in child_names:
        obj = getattr(inst, name, None)
        if obj is not None and hasattr(obj, "region"):
            obj.region = value

from typing_extensions import dataclass_transform  # or from typing in Py3.11+

def mirror_to_dict(inst, attribute, value):
    # Only mirror real attrs fields; this hook is only called for them anyway.
    # Remove key if None, else set it.
    if value is None:
        super(type(inst), inst).pop(attribute.name, None)
    else:
        super(type(inst), inst).__setitem__(attribute.name, value)
    return value  # must return the (possibly converted) value

@dataclass_transform(field_specifiers=(attr.field,))
def offbeat_define(_cls=None, **kwargs):
    def wrap(cls):
        return attr.define(
            slots=True,
            on_setattr=[attr.setters.convert, attr.setters.validate, mirror_to_dict],
            field_transformer=auto_type_validator, 
            repr=False,
            kw_only=True
        )(cls)
    return wrap if _cls is None else wrap(_cls)

# tiny converters

def _to_Vector(x) -> Vector:
    """Accept Vector, List, list/tuple, or numpy ndarray; return ffn Vector wrapper."""
    if isinstance(x, Vector):
        return x 
    # allow List or sequences
    if isinstance(x, (List, list, tuple)):
        if(len(x)==3.0):
            if all(isinstance(x_i, (float, int)) for x_i in x):
                return Vector(x[0], x[1], x[2])
            else:
                raise TypeError(f"For Vector {x}, expected either Vector or List, list/tuple, or numpy.ndarray of size 3.0")
        else:
            raise TypeError(f"For Vector {x}, expected either Vector or List, list/tuple, or numpy.ndarray of size 3.0")

    # allow plain sequences
    if isinstance(x, (list, tuple)):
        if(len(x)==3.0):
            return Vector(x)
    # # allow numpy arrays without hard-depending on numpy
    # try:
    #     import numpy as np  # local import: optional dependency
    #     if isinstance(x, np.ndarray):
    #         return List(x.tolist())
    # except Exception:
    #     pass
    raise TypeError("Expected either Vector or List, list/tuple, or numpy.ndarray of size 3.0")

def _to_List_any(x) -> List:
    """Accept List, list/tuple, or numpy ndarray; return ffn List wrapper."""
    if isinstance(x, List):
        return x
    # allow plain sequences
    if isinstance(x, (list, tuple)):
        return List(x)
    # allow numpy arrays without hard-depending on numpy
    try:
        import numpy as np  # local import: optional dependency
        if isinstance(x, np.ndarray):
            return List(x.tolist())
    except Exception:
        pass
    raise TypeError("Expected List, list/tuple, or numpy.ndarray")

def _to_List_float(x) -> List:
    L = _to_List_any(x)
    # coerce elements to float (or leave as is if you prefer)
    return List([float(v) for v in L])

def _to_List_str(x) -> List:
    L = _to_List_any(x)
    return List([str(v) for v in L])

def _is_iterable_not_str(x):
    try:
        iter(x)
    except TypeError:
        return False
    return not isinstance(x, (str, bytes))

def _repr_trunc(obj, maxlen=120):
    s = repr(obj)
    return s if len(s) <= maxlen else s[: maxlen - 3] + "..."

def _to_List_tuple_float(x) -> List:
    """
    Convert x to your List wrapper of tuples[float, ...].
    Accepts: your List, list/tuple of iterables, numpy arrays.
    """
    L = _to_List_any(x)  # reuses your existing helper -> returns List or wraps to List
    out = []
    for i, item in enumerate(L):
        if not _is_iterable_not_str(item):
            raise TypeError(f"List \"{_repr_trunc(x)}\" must be a tuple-list! The element [{i}] must be an iterable of numbers (e.g., tuple[float, ...]); "
                f"got \"{item}\" of type {type(item)}!")
        try:
            tup = tuple(float(v) for v in item)
        except (TypeError, ValueError):
            raise TypeError(f"List \"{_repr_trunc(x)}\" must be a tuple-list! The element [{i}] contains non-numeric values: {item!r}")
        out.append(tup)
    return List(out)

def _to_List_tuple2_float(x) -> List:
    """
    Like above but enforces exactly 2 elements per tuple.
    """
    L = _to_List_any(x)
    out = []
    for i, item in enumerate(L):
        if not _is_iterable_not_str(item):
            raise TypeError(f"List \"{_repr_trunc(x)}\" must be a tuple-list! The element [{i}] must be a 2-tuple/list of numbers, got {type(item)!r}")
        try:
            a, b = item  # will raise if len != 2
        except Exception:
            raise TypeError(f"List \"{_repr_trunc(x)}\" must be a tuple-list! The element [{i}] must have length 2, got {item!r}")
        try:
            tup = (float(a), float(b))
        except (TypeError, ValueError):
            raise TypeError(f"List \"{_repr_trunc(x)}\" must be a tuple-list! The element [{i}] contains non-numeric values: {item!r}")
        out.append(tup)
    return List(out)