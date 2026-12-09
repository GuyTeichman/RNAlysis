import inspect
from types import SimpleNamespace

import pytest
from PyQt6 import QtWidgets

from rnalysis import enrichment, fastq, filtering
from rnalysis.gui import gui, gui_widgets
from rnalysis.utils import generic


# Dedicated plotting dialogs already name these actions.
_CUSTOM_LABELS = {
    'enrichment.enrichment_bar_plot',
    'enrichment.gene_ontology_graph',
    'enrichment.kegg_pathway_graph',
    'enrichment.upset_plot',
    'enrichment.venn_diagram',
}

_LITERAL_PARAMETERS = {
    # The dedicated differential expression dialogs supply a comparison picker.
    ('CountFilter.differential_expression_deseq2', 'comparisons'),
    ('CountFilter.differential_expression_deseq2_simplified', 'comparisons'),
    ('CountFilter.differential_expression_limma_voom', 'comparisons'),
    ('CountFilter.differential_expression_limma_voom_simplified', 'comparisons'),
    # Existing optional or free-form inputs in table-derived dialogs.
    ('Filter.filter_percentile', 'interpolate'),
    ('Filter.split_by_percentile', 'interpolate'),
    ('Filter.transform', 'function'),
    ('FoldChangeFilter.randomization_test', 'ref'),
}


@pytest.fixture
def reflected_functions(qapp):
    functions = {}
    for api_type, page in (
        (filtering.Filter, gui.FilterTabPage),
        (filtering.CountFilter, gui.FilterTabPage),
        (filtering.DESeqFilter, gui.FilterTabPage),
        (filtering.FoldChangeFilter, gui.FilterTabPage),
        (enrichment.FeatureSet, gui.SetTabPage),
        (enrichment.RankedSet, gui.SetTabPage),
    ):
        if page is gui.SetTabPage:
            tab = page('contract', api_type([], 'contract'))
            actions = tab.get_all_actions()
            tab.deleteLater()
        else:
            obj = api_type.__new__(api_type)
            tab = SimpleNamespace(
                obj=lambda obj=obj: obj,
                EXCLUDED_FUNCS=page.EXCLUDED_FUNCS,
                SUMMARY_FUNCS=page.SUMMARY_FUNCS,
                CLUSTERING_FUNCS=page.CLUSTERING_FUNCS,
                GENERAL_FUNCS=page.GENERAL_FUNCS,
            )
            actions = page.get_all_actions(tab)
        for names in actions.values():
            for name in names:
                func = getattr(api_type, name)
                if getattr(func, '__module__', '').startswith('rnalysis'):
                    functions[page.__name__, func.__qualname__] = (func, gui.FuncTypeStack.EXCLUDED_PARAMS)

    for func in gui.EnrichmentWindow.ANALYSIS_FUNCS.values():
        functions['EnrichmentWindow', func.__qualname__] = (func, gui.EnrichmentWindow.EXCLUDED_PARAMS)

    for module in (fastq, enrichment):
        for name, func in inspect.getmembers(module, inspect.isfunction):
            if name.startswith('_') or func.__module__ != module.__name__:
                continue
            if func is getattr(fastq, 'cutadapt_main', None):
                # A subprocess entry point with no GUI action.
                continue
            excluded = {'legacy_args'}
            if name in gui.SetVisualizationWindow.VISUALIZATION_FUNCS.values():
                excluded = gui.SetVisualizationWindow.EXCLUDED_PARAMS
            functions['Module', f'{module.__name__.split(".")[-1]}.{name}'] = (func, excluded)

    return functions


def test_reflected_actions_have_labels(reflected_functions):
    missing_labels = {
        qualified
        for (_, qualified), (func, _) in reflected_functions.items()
        if not getattr(func, 'readable_name', None)
    }
    assert missing_labels == _CUSTOM_LABELS


def test_reflected_parameters_have_concrete_widgets(reflected_functions):
    literal_parameters = set()
    for (surface, qualified), (func, excluded) in reflected_functions.items():
        for name, param in generic.get_method_signature(func).items():
            if name in excluded or param.kind in (param.VAR_POSITIONAL, param.VAR_KEYWORD):
                continue
            widget = gui_widgets.param_to_widget(param, name)
            try:
                if isinstance(widget, QtWidgets.QTextEdit) or widget.findChild(QtWidgets.QTextEdit):
                    literal_parameters.add((surface, qualified, name))
            finally:
                widget.deleteLater()

    assert literal_parameters == {('FilterTabPage', func, arg) for func, arg in _LITERAL_PARAMETERS}
