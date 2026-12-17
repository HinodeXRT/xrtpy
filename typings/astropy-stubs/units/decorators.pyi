# Partial type stub for astropy.units.decorators, which has no type
# annotations. Without it, type checkers infer that functions decorated with
# `@u.quantity_input` return `Unknown`. These overloads keep the decorated
# function's signature. Other modules in astropy are not affected, because
# py.typed in astropy-stubs marks this stub package as partial (PEP 561).

from collections.abc import Callable
from typing import Any, ParamSpec, TypeVar, overload

__all__ = ["quantity_input"]

_P = ParamSpec("_P")
_R = TypeVar("_R")

@overload
def quantity_input[**P, R](
    func: Callable[_P, _R],
    /,
    *,
    strict_dimensionless: bool = ...,
    **kwargs: Any,
) -> Callable[_P, _R]: ...
@overload
def quantity_input(
    func: None = None,
    /,
    *,
    strict_dimensionless: bool = ...,
    **kwargs: Any,
) -> Callable[[Callable[_P, _R]], Callable[_P, _R]]: ...
