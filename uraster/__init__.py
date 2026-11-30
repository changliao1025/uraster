"""
uraster - A Python package for unstructured raster processing and remapping
"""

__version__ = "0.1.10"
__author__ = "Chang Liao"
__email__ = "changliao.climate@gmail.com"

import logging

# Silence verbose third-party loggers that can flood Jupyter IOPub channels
for _name in (
    "trame",
    "trame_server",
    "trame_client",
    "trame_rca",
    "wslink",
    "aiohttp",
    "matplotlib",
    "asyncio",
):
    logging.getLogger(_name).setLevel(logging.WARNING)

from .classes.sraster import SRaster

# Import main classes for easier access
from .classes.uraster import URaster

# Two-tier workflow configuration and orchestration API
from .config import (
    DEFAULT_CONFIG,
    URasterWorkflow,
    URasterWorkflowSpec,
    compile_remap_workflow,
    create_workflow,
    dump_workflow_config,
    load_workflow_config,
)
from .operation.extract import extract_raster_by_mesh, extract_raster_by_polygon

__all__ = [
    "URaster",
    "SRaster",
    "extract_raster_by_mesh",
    "extract_raster_by_polygon",
    "URasterWorkflow",
    "URasterWorkflowSpec",
    "create_workflow",
    "load_workflow_config",
    "dump_workflow_config",
    "compile_remap_workflow",
    "DEFAULT_CONFIG",
]
