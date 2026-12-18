# Fast Calculations

As PAGOS has Monte Carlo modelling capabilities, it is likely that you will need to run the model functions that you write many thousands of times. This means slow Python code is **bad**! This is a particularly serious problem when it comes to our unit conversions: every time a unit conversion takes place in Pint, new quantites are created and old ones are destroyed, managing a lot of memory and wasting a lot of time.

As an example, let's take this extremely simple equation:

$$
c = a + b
$$

We could write this in Python as:
```py
def myfunc(a, b):
    c = a + b
    return c
```
Let us imagine we are given $a$ in cm, $b$ in m and we want $c$ in mm. The obvious solution is:

$$
c \text{ [mm]} = 10a \text{ [cm]} + 1000b \text{ [m]}
$$

which we would have to re-write as:
```py
def myfunc(a, b):
    c = 10*a + 1000*b
    return c
```
But we can imagine that with a more complicated function, dealing with these units will quickly become a tedious task: every instance of conversion must be verified to be correct, and we would have to write a new function every time the input units are different. A better way is of course to use the `@unit_aware` decorator:
```py
@unit_aware({'a':'cm', 'b':'m'}, 'mm')
def myfunc(a, b):
    c = a + b
    return c
```
This will perform the conversions for us automatically, both externally (e.g. if we input `a=pQ(..., "km"), b=pQ(..., "m")`) and internally (the multiplications implicit in conversion). PAGOS does this by performing "surgery" on the _Abstract Syntax Trees_ (ASTs) of decorated functions. For the simple conversions that we require, we only need multiplicative changes to the internal variables. Below is a diagrammatic representation of what happens to the node of a variable in the AST:
![Example transformation of m into mm](../img/conversion_diagram.svg)

For our example function, this happens to every node for which a conversion is necessary.

![The AST of myfunc before and after @unit_aware rewrites it](../img/myfunc_diagram.svg)

This is the version of the function that will be run every time the function is called. This is advantageous, as it means conversions using Pint only have to happen _once_ (outside the function body), and all of the internal conversions are purely mathematical, no longer requiring lots of memory management.

The whole process of the AST surgery is shown below as an animation.

![The AST of myfunc being rewritten by @unit_aware, one node visit at a time](../img/myfunc_ast_visits.gif)

## Necessity of `@unit_lookup`
In the previous section, it was mentioned that `@unit_lookup` was necessary to mark getter functions for parsing. This AST parsing is precisely the reason why: if we did not mark getter functions, the AST parser would not know which units it was dealing with when calling the getter.

