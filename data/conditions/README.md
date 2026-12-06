# Conditions

Each `.yml` file in this folder defines a condition: a set of changes to yeast-GEM, such as the medium, the oxygen availability or the nitrogen source.

| File | Condition |
| --- | --- |
| `minimal_Y6.yml` | Minimal medium for aerobic glucose-limited growth |
| `anaerobic.yml` | Anaerobic growth |
| `glycine_nitrogen.yml` | Glycine as sole nitrogen source |
| `nitrogen_limitation.yml` | Nitrogen limitation |
| `carnitine.yml` | Carnitine in the medium |

## MATLAB

With the `code` folder on the path, `applyYeastCondition` takes the model and the name of a file in this folder, without `.yml`:

```matlab
model = loadYeastYaml;
model = applyYeastCondition(model,'anaerobic');
```

`model` is a RAVEN model structure; `loadYeastYaml` needs RAVEN, `applyYeastCondition` does not. The help text (`help applyYeastCondition`) lists the steps a file can contain.

## Python

`yeastgem.conditions.apply` takes a cobrapy model and the name of a file in this folder, without `.yml`, and changes the model in place:

```python
from yeastgem import conditions, io

model = io.load_yeast_yaml()
conditions.apply(model, "anaerobic")
```

The module needs only cobrapy and pyyaml.

## Both languages

- A path to a `.yml` file can be given instead of a name.
- The two implementations read the same files and apply the same steps in the same order. A test in `code/python/tests` compares the Python result with reference results made by the MATLAB function.
- A file changes the model it is given. To combine conditions, apply them one after the other; a later bound on a reaction replaces an earlier one.
- The condition is checked before the model is changed. An invalid value, or an identifier that is not in the model, is an error and leaves the model as it was.
- A new condition is a new `.yml` file in this folder; no code change is needed.
