# U0 · Installation

bem needs Python 3.11 or later and NumPy.

```bash
pip install "bem @ git+https://github.com/samhughes-fea/bem"
```

For development, with the tests and the documentation tools:

```bash
git clone https://github.com/samhughes-fea/bem
cd bem
pip install -e ".[dev,docs]"
pytest -q
```
