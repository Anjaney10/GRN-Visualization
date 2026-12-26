"""Compatibility entry point delegating to ``app.py``.

Allows both ``streamlit run app.py`` and ``streamlit run grn_visualization.py``.
"""

from app import main

if __name__ == "__main__":
    main()
