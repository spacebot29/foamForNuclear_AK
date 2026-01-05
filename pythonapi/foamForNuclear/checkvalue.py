import copy
from types import UnionType
import numpy as np
from collections.abc import Iterable, Mapping


def check_value(name, value, accepted_values):
    """Ensure that an object's value is contained in a set of acceptable values.

    Parameters
    ----------
    name : str
        Description of value being checked
    value : collections.Iterable
        Object to check
    accepted_values : collections.Container
        Container of acceptable values

    """

    if value not in accepted_values:
        msg = (f'Unable to set "{name}" to "{value}" since it is not in '
               f'"{accepted_values}"')
        raise ValueError(msg)


def check_positive(name, value, is_strict: bool=False):
    """
    Ensure that an object's value is strictly positive.

    Parameters
    ----------
    name : str
        Description of value being checked
    value : collections.Iterable
        Object to check
    is_strict : bool
        If True, test `value > 0`. Else `value >= 0`
    """

    if (is_strict and value <= 0):
        msg = f"{name} must be strictly positive, found {name} = {value}"
        raise ValueError(msg)

    if (not is_strict and value < 0):
        msg = f"{name} must be positive or null, found {name} = {value}"
        raise ValueError(msg)


def check_type(name, value, expected_type, expected_iter_type=None, *, none_ok=False):
    """Ensure that an object is of an expected type. Optionally, if the object is
    iterable, check that each element is of a particular type.

    Parameters
    ----------
    name : str
        Description of value being checked
    value : object
        Object to check type of
    expected_type : type or Iterable of type
        type to check object against
    expected_iter_type : type or Iterable of type or None, optional
        Expected type of each element in value, assuming it is iterable. If
        None, no check will be performed.
    none_ok : bool, optional
        Whether None is allowed as a value

    """
    if none_ok and value is None:
        return
    
    # --- normalize unions for isinstance ---
    if isinstance(expected_type, UnionType):          # int | float
        expected_type = expected_type.__args__                        # (int, float)
    else:
        expected_type = expected_type

    if not isinstance(value, expected_type):
        if isinstance(expected_type, Iterable):
            msg = 'Unable to set "{}" to "{}" which is not one of the ' \
                  'following types: "{}"'.format(name, value, ', '.join(
                      [t.__name__ for t in expected_type]))
        else:
            print(isinstance(expected_type, UnionType))
            msg = (f'Unable to set "{name}" to "{value}" which is not of type "'
                   f'{expected_type.__name__}"')
        raise TypeError(msg)

    if expected_iter_type:
        if isinstance(value, np.ndarray):
            if not issubclass(value.dtype.type, expected_iter_type):
                msg = (f'Unable to set "{name}" to "{value}" since each item '
                       f'must be of type "{expected_iter_type.__name__}"')
                raise TypeError(msg)
            else:
                return

        for item in value:
            if not isinstance(item, expected_iter_type):
                if isinstance(expected_iter_type, Iterable):
                    msg = 'Unable to set "{}" to "{}" since each item must be ' \
                          'one of the following types: "{}"'.format(
                              name, value, ', '.join([t.__name__ for t in
                                                      expected_iter_type]))
                else:
                    msg = (f'Unable to set "{name}" to "{value}" since each '
                           f'item must be of type "{expected_iter_type.__name__}"')
                raise TypeError(msg)


class CheckedList(list):
    """A list for which each element is type-checked as it's added

    Parameters
    ----------
    expected_type : type or Iterable of type
        Type(s) which each element should be
    name : str
        Name of data being checked
    items : Iterable, optional
        Items to initialize the list with

    """

    def __init__(self, expected_type, name, items=None):
        super().__init__()
        self.expected_type = expected_type
        self.name = name
        if items is not None:
            for item in items:
                self.append(item)

    def __add__(self, other):
        new_instance = copy.copy(self)
        new_instance += other
        return new_instance

    def __radd__(self, other):
        return self + other

    def __iadd__(self, other):
        check_type('CheckedList add operand', other, Iterable,
                   self.expected_type)
        for item in other:
            self.append(item)
        return self

    def append(self, item):
        """Append item to list

        Parameters
        ----------
        item : object
            Item to append

        """
        check_type(self.name, item, self.expected_type)
        super().append(item)

    def insert(self, index, item):
        """Insert item before index

        Parameters
        ----------
        index : int
            Index in list
        item : object
            Item to insert

        """
        check_type(self.name, item, self.expected_type)
        super().insert(index, item)

    def extend(self, iterable):
        """Extend list by appending each element."""
        check_type('CheckedList extend operand', iterable, Iterable, self.expected_type)
        for item in iterable:
            self.append(item)   


class CheckedDict(dict):
    """
    A dict for which each key/value is type-checked as it's added.

    Parameters
    ----------
    expected_key_type : type or Iterable[type]
        Allowed type(s) for keys.
    expected_value_type : type or Iterable[type]
        Allowed type(s) for values.
    name : str
        Name of the field being checked (for error messages).
    items : Mapping, optional
        Initial mapping to populate the dict.
    """

    def __init__(self, expected_key_type, expected_value_type, name, items=None):
        super().__init__()
        self.expected_key_type = expected_key_type
        self.expected_value_type = expected_value_type
        self.name = name

        if items is not None:
            if not isinstance(items, Mapping):
                raise TypeError(
                    f"{self.name}: Expected a mapping to initialize CheckedDict, got {type(items)}"
                )
            for k, v in items.items():
                self._check_and_set(k, v)

    # Internal check utility
    def _check_and_set(self, key, value):
        check_type(f"{self.name} key", key, self.expected_key_type)
        check_type(f"{self.name} value", value, self.expected_value_type)
        super().__setitem__(key, value)

    # --- Mutating methods overridden to enforce validation ---

    def __setitem__(self, key, value):
        self._check_and_set(key, value)

    def update(self, other=None, **kwargs):
        if other is not None:
            if not isinstance(other, Mapping):
                raise TypeError(
                    f"{self.name}: update() expects a mapping, got {type(other)}"
                )
            for k, v in other.items():
                self._check_and_set(k, v)
        for k, v in kwargs.items():
            self._check_and_set(k, v)

    def setdefault(self, key, default=None):
        check_type(f"{self.name} key", key, self.expected_key_type)
        if key not in self:
            check_type(f"{self.name} value", default, self.expected_value_type)
        return super().setdefault(key, default)

    # --- Optional: copy behavior (like CheckedList __add__/__iadd__) ---

    def copy(self):
        return CheckedDict(
            self.expected_key_type,
            self.expected_value_type,
            self.name,
            items=self,
        )