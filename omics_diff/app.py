import dash
from dash import Dash, dcc, html, Input, Output, State, ALL
import pandas as pd
import traceback
from .utils.io import parse_h5ad_from_contents, adata_to_point_df, detect_he_image
from .utils.visualize import create_scatter

def create_app(preloaded_adatas=None, preloaded_images=None):
    """
    Dash app. Can accept preloaded adatas/images (for CLI startup).
    """
    app = Dash(__name__, suppress_callback_exceptions=True)
    app.title = "omics-diff"

    app.layout = html.Div([
        html.H2("omics-diff — Spatial Omics Visual Comparison"),
        html.P("Upload multiple .h5ad files and optional background images."),
        dcc.Upload(
            id="upload-data",
            children=html.Div(["Drag and drop .h5ad files here or click to select (multiple allowed)"]),
            style={"width": "100%","height": "80px","lineHeight": "80px",
                   "borderWidth": "1px","borderStyle": "dashed","borderRadius": "5px","textAlign": "center"},
            multiple=True
        ),
        html.Div(id="file-list", style={"marginTop": "6px","fontStyle": "italic"}),
        html.Div([
            html.Div([
                html.Label("Choose obs property to visualize:"),
                dcc.Dropdown(
                    id="obs-prop-dropdown", options=[{"label":"cell_type","value":"cell_type"}],
                    value="cell_type", clearable=False
                )
            ], style={"flex": "0 0 360px"}),
            html.Div([
                html.Label("Filter labels:"),
                dcc.Dropdown(
                    id="label-filter",
                    options=[{"label":"All","value":"ALL"}],
                    value=["ALL"],
                    multi=True,
                    clearable=False,
                    placeholder="Select labels...",
                    style={"minWidth": "200px"}
                )
            ], style={"flex": "0 0 360px"})
        ], style={"display": "flex", "alignItems": "center", "gap": "12px", "marginTop": "10px"}),
        html.Div([
            html.Label("Point Opacity:"),
            dcc.Slider(
                id="opacity-slider",
                min=0,
                max=1,
                step=0.1,
                value=0.8,
                marks={i/10: str(i/10) for i in range(0, 11, 2)},
                tooltip={"placement": "bottom", "always_visible": True}
            )
        ], style={"width":"40%","marginTop":"10px"}),
        html.Div([
            html.Button("Clear Selection", id="clear-button", n_clicks=0,
                       style={"padding":"8px 16px","backgroundColor":"#f44336","color":"white",
                              "border":"none","borderRadius":"4px","cursor":"pointer","marginRight":"10px"}),
            dcc.Checklist(
                id="show-plotly-hover",
                options=[{"label": "Show Plotly hover labels", "value": "show"}],
                value=[],  # Default: unchecked (hide labels)
                style={"display":"inline-block"}
            )
        ], style={"width":"40%","marginTop":"10px"}),
        dcc.Store(id="stored-dfs"),
        dcc.Store(id="stored-images"),
        dcc.Store(id="stored-extents"),
        dcc.Store(id="hover-coords"),
        dcc.Store(id="fixed-coords"),
        dcc.Interval(id="hover-interval", interval=50, disabled=True),  # Fast update interval
        html.Div(id="plots-container", style={"display":"flex","flexWrap":"wrap","gap":"10px","marginTop":"12px"}),
        html.Div(id="hover-info", style={"marginTop":"12px","fontWeight":"bold"})
    ], style={"padding":"12px"})

    # Handle uploads
    @app.callback(
        Output("stored-dfs","data"),
        Output("stored-images","data"),
        Output("stored-extents","data"),
        Output("file-list","children"),
        Output("obs-prop-dropdown","options"),
        Input("upload-data","contents"),
        State("upload-data","filename"),
        State("stored-dfs","data"),
        State("stored-images","data"),
        State("stored-extents","data"),
    )
    def handle_upload(contents_list, filenames, existing_dfs, existing_images, existing_extents):
        dfs = []
        images = []
        extents = []
        all_filenames = []

        if existing_dfs:
            dfs = [pd.read_json(s, orient="records") for s in existing_dfs]
        if existing_images:
            images = list(existing_images)
        if existing_extents:
            extents = list(existing_extents)

        # ensure extents aligns with existing dfs; if missing compute and append once
        if dfs and len(extents) < len(dfs):
            for i, df0 in enumerate(dfs):
                if i < len(extents):
                    continue
                try:
                    xm, xM = float(df0["x"].min()), float(df0["x"].max())
                    ym, yM = float(df0["y"].min()), float(df0["y"].max())
                    extents.append({"x_min": xm, "x_max": xM, "y_min": ym, "y_max": yM})
                except Exception:
                    extents.append(None)

        obs_candidates = set()

        for df in dfs:
            obs_candidates.update([c for c in df.columns if c not in ("x","y","cell_id")])

        image_exts = (".png", ".jpg", ".jpeg", ".tif", ".tiff", ".svs", ".bmp", ".gif", ".webp")
        if contents_list:
            all_filenames.extend(filenames)
            for contents, fname in zip(contents_list, filenames):
                lower = (fname or "").lower()
                try:
                    # If the uploaded file is an image, create an image-only dataset
                    if any(lower.endswith(ext) for ext in image_exts) or (isinstance(contents, str) and contents.startswith("data:image")):
                        # require at least one existing dataset to copy from
                        if len(dfs) == 0:
                            # if no dfs yet, skip image-only creation (adata should be uploaded first)
                            images.append(None)
                            extents.append(None)
                            continue
                        # copy the first dataset and insert as the new first dataset so it appears leftmost
                        base_df = dfs[0]
                        df_copy = base_df.copy()
                        dfs.insert(0, df_copy)

                        # compute alignment extents from base dataset
                        x_min, x_max = float(base_df["x"].min()), float(base_df["x"].max())
                        y_min, y_max = float(base_df["y"].min()), float(base_df["y"].max())

                        # store image metadata as a dict so render_plots can detect image-only panels
                        img_meta = {
                            "b64_png": contents,
                            "x_min": x_min,
                            "x_max": x_max,
                            "y_min": y_min,
                            "y_max": y_max,
                            "image_only": True
                        }
                        images.insert(0, img_meta)
                        # insert extents for the image panel at index 0 using base extents
                        try:
                            base_extent = {"x_min": x_min, "x_max": x_max, "y_min": y_min, "y_max": y_max}
                        except Exception:
                            base_extent = None
                        extents.insert(0, base_extent)
                        # update obs candidates with same columns as base (no new obs props)
                        obs_candidates.update([c for c in df_copy.columns if c not in ("x","y","cell_id")])
                    else:
                        # treat as AnnData
                        adata = parse_h5ad_from_contents(contents, fname)
                        df = adata_to_point_df(adata, obs_prop="cell_type")
                        dfs.append(df)
                        obs_candidates.update([c for c in df.columns if c not in ("x","y","cell_id")])
                        img = detect_he_image(adata, version="hires")
                        images.append(img if img is not None else None)
                        # capture extent for this newly appended dataset
                        try:
                            xm, xM = float(df["x"].min()), float(df["x"].max())
                            ym, yM = float(df["y"].min()), float(df["y"].max())
                            extents.append({"x_min": xm, "x_max": xM, "y_min": ym, "y_max": yM})
                        except Exception:
                            extents.append(None)
                except Exception as e:
                    tb = traceback.format_exc()
                    print(f"Error processing {fname}:\n{tb}")
                    return dash.no_update, dash.no_update, dash.no_update, html.Div([f"Failed processing {fname}: {e}"]), dash.no_update

            file_list_display = html.Ul([html.Li(f"Dataset {i+1}") for i in range(len(dfs))])
        else:
            file_list_display = html.Ul([html.Li(f"Dataset {i+1}") for i in range(len(dfs))])

        obs_options = [{"label":str(o),"value":str(o)} for o in sorted(obs_candidates)]
        if not obs_options:
            obs_options=[{"label":"cell_type", "value":"cell_type"}]

        # ensure images list aligns with dfs list
        while len(images) < len(dfs):
            images.append(None)

        # Build a friendly file list that names image-only panels as 'Raw image'
        items = []
        data_counter = 0
        for idx in range(len(dfs)):
            is_image_only = images and idx < len(images) and isinstance(images[idx], dict) and images[idx].get("image_only")
            if is_image_only:
                label = "Raw image"
            else:
                data_counter += 1
                label = f"Dataset {data_counter}"
            items.append(html.Li(label))
        file_list_display = html.Ul(items)

        dfs_serial = [d.to_json(orient="records") for d in dfs]
        return dfs_serial, images, extents, file_list_display, obs_options


    @app.callback(
        Output("label-filter", "options"),
        Output("label-filter", "value"),
        Input("stored-dfs", "data"),
        Input("obs-prop-dropdown", "value"),
        State("stored-images", "data")
    )
    def update_label_filter(dfs_serial, obs_prop, images):
        # Build label options from stored dfs (skip image-only panels)
        opts = []
        vals = []
        if not dfs_serial:
            return opts, vals
        dfs = [pd.read_json(s, orient="records") for s in dfs_serial]
        labels = set()
        for i, df in enumerate(dfs):
            # skip image-only panels
            if images and i < len(images) and isinstance(images[i], dict) and images[i].get("image_only"):
                continue
            if obs_prop in df.columns:
                vals_in = df[obs_prop].dropna().unique().tolist()
                for v in vals_in:
                    labels.add(str(v))

        if labels:
            sorted_labels = sorted(labels)
            opts = [{"label": "All", "value": "ALL"}] + [{"label": str(l), "value": str(l)} for l in sorted_labels]
            vals = ["ALL"]
        return opts, vals

    # Update hover coordinates from hover
    @app.callback(
        Output("hover-coords","data"),
        Input({"type":"compare-graph","index":ALL},"hoverData"),
        State("fixed-coords","data"),
        prevent_initial_call=True
    )
    def update_hover_coords(all_hover_data, fixed_coords):
        # If there's a fixed position, don't update on hover
        if fixed_coords:
            return dash.no_update

        for hd in all_hover_data:
            if hd and hd.get("points"):
                point = hd["points"][0]
                return {"x": point.get("x"), "y": point.get("y")}
        return dash.no_update  # Changed from None to prevent clearing

    # Fix position on click
    @app.callback(
        Output("fixed-coords","data"),
        Input({"type":"compare-graph","index":ALL},"clickData"),
        Input("clear-button","n_clicks"),
        State("fixed-coords","data"),
        prevent_initial_call=True
    )
    def fix_coords(all_click_data, clear_clicks, current_fixed):
        ctx = dash.callback_context
        if not ctx.triggered:
            return None

        trigger_id = ctx.triggered[0]["prop_id"]

        # If clear button was clicked, clear fixed coords
        if "clear-button" in trigger_id:
            return None

        # If a point was clicked, fix the coordinates
        for cd in all_click_data:
            if cd and cd.get("points"):
                point = cd["points"][0]
                return {"x": point.get("x"), "y": point.get("y")}

        return current_fixed

    # render plots with crosshairs
    @app.callback(
        Output("plots-container","children"),
        Input("stored-dfs","data"),
        Input("stored-images","data"),
        Input("obs-prop-dropdown","value"),
        Input("label-filter","value"),
        Input("opacity-slider","value"),
        Input("hover-coords","data"),
        Input("fixed-coords","data"),
        Input("show-plotly-hover","value")
    )
    def render_plots(dfs_serial, images, obs_prop, label_values, opacity, hover_coords, fixed_coords, show_plotly_hover):
        if not dfs_serial:
            return "No data"
        dfs = [pd.read_json(s, orient="records") for s in dfs_serial]

        # Use fixed coords if available, otherwise use hover coords
        display_coords = fixed_coords if fixed_coords else hover_coords

        # Build panel titles so datasets are numbered only for real datasets
        panel_titles = []
        data_counter = 0
        for idx in range(len(dfs)):
            is_image_only = images and idx < len(images) and isinstance(images[idx], dict) and images[idx].get("image_only")
            if is_image_only:
                panel_titles.append("Raw image")
            else:
                data_counter += 1
                panel_titles.append(f"Dataset {data_counter}")

        plots = []
        # Determine which labels are selected for filtering
        selected_labels = set()
        if label_values and "ALL" not in label_values:
            selected_labels = set([str(v) for v in label_values])

        for i, df in enumerate(dfs):
            # Determine background image and per-panel opacity (image-only panels use opacity=0)
            bg = None
            per_opacity = opacity
            image_only_flag = False
            im_meta = None
            if images and i < len(images):
                im = images[i]
                if isinstance(im, dict):
                    im_meta = im
                    bg = im.get("b64_png")
                    if im.get("image_only"):
                        per_opacity = 0
                        image_only_flag = True
                else:
                    bg = im


            # Determine panel title from precomputed list (ensures Dataset numbering starts at 1)
            panel_title = panel_titles[i] if i < len(panel_titles) else ("Raw image" if image_only_flag else f"Dataset {i+1}")

            # Prepare dataframe to plot: apply label filtering for non-image panels
            df_to_plot = df
            if not image_only_flag and selected_labels:
                if obs_prop in df.columns:
                    df_to_plot = df[df[obs_prop].astype(str).isin(selected_labels)]

            # For image-only panels, create scatter normally and leave axes/image placement unchanged
            if image_only_flag:
                fig = create_scatter(
                    df_to_plot, obs_prop=obs_prop, title=panel_title,
                    background_image=None, opacity=per_opacity
                )
            else:
                # Preserve full-data extents so filtering doesn't change axis ranges for dataset panels
                x_min_full, x_max_full = float(df["x"].min()), float(df["x"].max())
                y_min_full, y_max_full = float(df["y"].min()), float(df["y"].max())

                # create scatter without embedding image; we'll add image using full extents
                fig = create_scatter(
                    df_to_plot, obs_prop=obs_prop, title=panel_title,
                    background_image=None, opacity=per_opacity
                )

                # Force axis ranges to the full dataset extents so filtering doesn't change the viewport
                try:
                    fig.update_layout(
                        xaxis=dict(range=[x_min_full, x_max_full], scaleanchor="y", scaleratio=1),
                        yaxis=dict(range=[y_min_full, y_max_full], autorange="reversed", constrain="domain")
                    )
                except Exception:
                    pass

                # If a background image exists for this dataset panel, add it using full extents
                if bg:
                    try:
                        if hasattr(fig.layout, "images") and fig.layout.images:
                            fig.layout.images = []
                        fig.add_layout_image(
                            dict(
                                source=bg,
                                xref="x", yref="y",
                                x=x_min_full,
                                y=y_min_full,
                                sizex=(x_max_full - x_min_full),
                                sizey=(y_max_full - y_min_full),
                                sizing="stretch",
                                opacity=0.5,
                                layer="below"
                            )
                        )
                    except Exception:
                        pass

            # If this panel is image-only and we have image metadata, add the image above the traces
            if image_only_flag and im_meta and im_meta.get("b64_png"):
                try:
                    # For Raw image panel, use the dataframe extents or the stored image extents if present
                    x_min = float(df["x"].min())
                    x_max = float(df["x"].max())
                    y_min = float(df["y"].min())
                    y_max = float(df["y"].max())
                    # If image metadata contains explicit extents, prefer them for placement
                    if im_meta.get("x_min") is not None:
                        x_min = im_meta.get("x_min")
                    if im_meta.get("x_max") is not None:
                        x_max = im_meta.get("x_max")
                    if im_meta.get("y_min") is not None:
                        y_min = im_meta.get("y_min")
                    if im_meta.get("y_max") is not None:
                        y_max = im_meta.get("y_max")
                    # remove any existing layout images added by create_scatter
                    if hasattr(fig.layout, "images") and fig.layout.images:
                        fig.layout.images = []
                    fig.add_layout_image(
                        dict(
                            source=im_meta.get("b64_png"),
                            xref="x", yref="y",
                            x=x_min,
                            y=y_min,
                            sizex=(x_max - x_min),
                            sizey=(y_max - y_min),
                            sizing="stretch",
                            opacity=1.0,
                            layer="above"
                        )
                    )
                except Exception:
                    # If anything goes wrong, fall back to the default image handling
                    pass

            # Control Plotly hover based on checkbox
            if show_plotly_hover and "show" in show_plotly_hover:
                fig.update_layout(hovermode='closest')
            else:
                fig.update_layout(hovermode='closest')
                fig.update_traces(hovertemplate=None, hoverinfo='none')  # Hide hover template

            # Add crosshair lines if coordinates exist
            if display_coords and display_coords.get("x") is not None and display_coords.get("y") is not None:
                hover_x = display_coords["x"]
                hover_y = display_coords["y"]

                # determine extents to use for shapes: prefer full dataset extents for data panels,
                # prefer image metadata extents for image-only panels if available, otherwise fallback to df extents
                if image_only_flag:
                    if im_meta and isinstance(im_meta, dict):
                        x_min_use = im_meta.get("x_min") if im_meta.get("x_min") is not None else float(df["x"].min())
                        x_max_use = im_meta.get("x_max") if im_meta.get("x_max") is not None else float(df["x"].max())
                        y_min_use = im_meta.get("y_min") if im_meta.get("y_min") is not None else float(df["y"].min())
                        y_max_use = im_meta.get("y_max") if im_meta.get("y_max") is not None else float(df["y"].max())
                    else:
                        x_min_use = float(df["x"].min())
                        x_max_use = float(df["x"].max())
                        y_min_use = float(df["y"].min())
                        y_max_use = float(df["y"].max())
                else:
                    # non-image panel: x_min_full etc should be defined
                    x_min_use = x_min_full
                    x_max_use = x_max_full
                    y_min_use = y_min_full
                    y_max_use = y_max_full

                fig.add_shape(
                    type="line",
                    x0=hover_x, x1=hover_x,
                    y0=y_min_use, y1=y_max_use,
                    line=dict(color="black", width=2, dash="dash"),
                    layer="above"
                )

                fig.add_shape(
                    type="line",
                    x0=x_min_use, x1=x_max_use,
                    y0=hover_y, y1=hover_y,
                    line=dict(color="black", width=2, dash="dash"),
                    layer="above"
                )

            plots.append(html.Div(dcc.Graph(
                id={"type":"compare-graph","index":i},
                figure=fig,
                style={"flex":"0 0 420px"},
                config={'displayModeBar': False}  # Hide mode bar for cleaner look
            )))
        return plots

    # Show info based on hover or fixed coords
    @app.callback(
        Output("hover-info","children"),
        Input("hover-coords","data"),
        Input("fixed-coords","data"),
        State("stored-dfs","data"),
        State("obs-prop-dropdown","value"),
        State("stored-images","data"),
        prevent_initial_call=True
    )
    def show_info(hover_coords, fixed_coords, dfs_serial, obs_prop, images):
        if not dfs_serial:
            return "Upload data to begin."

        # Use fixed coords if available, otherwise use hover coords
        coords = fixed_coords if fixed_coords else hover_coords

        if not coords or coords.get("x") is None or coords.get("y") is None:
            return "Hover over or click on a point to compare across datasets."

        dfs = [pd.read_json(s, orient="records") for s in dfs_serial]

        pos_x = coords["x"]
        pos_y = coords["y"]

        tolerance = 10
        rows = []

        # Show if position is fixed
        status = " (FIXED - Click 'Clear Selection' to unlock)" if fixed_coords else " (Hovering)"
        rows.append(html.Div(
            f"Position: ({pos_x:.1f}, {pos_y:.1f}){status}",
            style={"fontWeight":"bold", "marginBottom":"8px"})
        )

        # Build panel labels so printed info uses 'Dataset N' where N indexes only real datasets
        panel_labels = []
        data_counter = 0
        for idx in range(len(dfs)):
            is_image_only = images and idx < len(images) and isinstance(images[idx], dict) and images[idx].get("image_only")
            if is_image_only:
                panel_labels.append("Raw image")
            else:
                data_counter += 1
                panel_labels.append(f"Dataset {data_counter}")

        for i, df in enumerate(dfs):
            # Skip image-only panels (they represent uploaded raw images, not real datasets)
            if images and i < len(images) and isinstance(images[i], dict) and images[i].get("image_only"):
                continue
            nearby = df[
                ((df["x"] - pos_x).abs() < tolerance) &
                ((df["y"] - pos_y).abs() < tolerance)
            ].copy()

            if len(nearby) > 0:
                nearby["distance"] = ((nearby["x"] - pos_x)**2 + (nearby["y"] - pos_y)**2)**0.5
                closest = nearby.loc[nearby["distance"].idxmin()]
                val = closest.get(obs_prop, "<missing>")
                cell_id_nearby = closest.get("cell_id", "unknown")
                dist = closest["distance"]
                # use panel label (which numbers only non-image datasets)
                panel_label = panel_labels[i] if i < len(panel_labels) else f"Dataset {i+1}"
                rows.append(html.Div(
                    f"{panel_label}: {val} (cell: {cell_id_nearby}, dist: {dist:.1f})",
                    style={"backgroundColor": "white",
                           "padding": "4px", "marginBottom": "2px"}
                ))
            else:
                panel_label = panel_labels[i] if i < len(panel_labels) else f"Dataset {i+1}"
                rows.append(html.Div(
                    f"{panel_label}: No cell nearby",
                    style={"backgroundColor": "white",
                           "padding": "4px", "marginBottom": "2px", "fontStyle": "italic"}
                ))

        return html.Div(rows)

    return app