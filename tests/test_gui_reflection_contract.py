import inspect
from types import SimpleNamespace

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


def _reflected_functions():
    functions = {}
    for api_type, page in (
        (filtering.Filter, gui.FilterTabPage),
        (filtering.CountFilter, gui.FilterTabPage),
        (filtering.DESeqFilter, gui.FilterTabPage),
        (filtering.FoldChangeFilter, gui.FilterTabPage),
        (enrichment.FeatureSet, gui.SetTabPage),
        (enrichment.RankedSet, gui.SetTabPage),
    ):
        obj = api_type.__new__(api_type)
        tab = SimpleNamespace(
            obj=lambda: obj,
            EXCLUDED_FUNCS=page.EXCLUDED_FUNCS,
            SUMMARY_FUNCS=page.SUMMARY_FUNCS,
            CLUSTERING_FUNCS=page.CLUSTERING_FUNCS,
            GENERAL_FUNCS=page.GENERAL_FUNCS,
        )
        for category, names in gui.TabPage.get_all_actions(tab).items():
            if page is gui.SetTabPage and category in ('Normalize', 'Cluster', 'Visualize'):
                continue
            for name in names:
                func = getattr(api_type, name)
                if getattr(func, '__module__', '').startswith('rnalysis'):
                    functions[func.__qualname__] = (func, gui.FuncTypeStack.EXCLUDED_PARAMS)

    for func in gui.EnrichmentWindow.ANALYSIS_FUNCS.values():
        functions[func.__qualname__] = (func, gui.EnrichmentWindow.EXCLUDED_PARAMS)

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
            functions[f'{module.__name__.split(".")[-1]}.{name}'] = (func, excluded)

    return functions


def test_reflected_actions_have_labels_and_concrete_parameter_widgets(qapp):
    missing_labels = set()
    literal_parameters = set()
    for qualified, (func, excluded) in _reflected_functions().items():
        if not getattr(func, 'readable_name', None):
            missing_labels.add(qualified)

        for name, param in generic.get_method_signature(func).items():
            if name in excluded or param.kind in (param.VAR_POSITIONAL, param.VAR_KEYWORD):
                continue
            widget = gui_widgets.param_to_widget(param, name)
            try:
                if isinstance(widget, QtWidgets.QTextEdit) or widget.findChild(QtWidgets.QTextEdit):
                    literal_parameters.add((qualified, name))
            finally:
                widget.deleteLater()

    assert missing_labels == _CUSTOM_LABELS
    assert literal_parameters == _LITERAL_PARAMETERS
