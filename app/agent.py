"""Compatibility import for the generated Agents CLI scaffold.

The screening pipeline implementation lives in ``screening``. The scaffolded
FastAPI/A2A runtime imports ``app.agent`` by default, so this module
re-exports the ADK app and root workflow without duplicating the
implementation.
"""

from screening.workflow import app, root_agent

__all__ = ["app", "root_agent"]
