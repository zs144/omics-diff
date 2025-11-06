# omics_diff/app.py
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
            html.Label("Choose obs property to visualize:"),
            dcc.Dropdown(
                id="obs-prop-dropdown", options=[{"label":"cell_type","value":"cell_type"}],
                value="cell_type", clearable=False
            )
        ], style={"width":"40%","marginTop":"10px"}),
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
            html.Label("Show disagreement highlighting:"),
            dcc.Checklist(
                id="show-disagreement",
                options=[{"label": "Highlight disagreements", "value": "show"}],
                value=["show"]
            )
        ], style={"width":"40%","marginTop":"10px"}),
        dcc.Store(id="stored-dfs"),
        dcc.Store(id="stored-images"),
        dcc.Store(id="hover-coords"),
        html.Div(id="plots-container", style={"display":"flex","flexWrap":"wrap","gap":"10px","marginTop":"12px"}),
        html.Div(id="disagreement-container", style={"marginTop":"20px"}),
        html.Div(id="hover-info", style={"marginTop":"12px","fontWeight":"bold"})
    ], style={"padding":"12px"})

    # Handle uploads
    @app.callback(
        Output("stored-dfs","data"),
        Output("stored-images","data"),
        Output("file-list","children"),
        Output("obs-prop-dropdown","options"),
        Input("upload-data","contents"),
        State("upload-data","filename"),
        State("stored-dfs","data"),  # Add existing dfs as state
        State("stored-images","data"),  # Add existing images as state
    )
    def handle_upload(contents_list, filenames, existing_dfs, existing_images):
        # Start with existing data if available
        dfs = []
        images = []
        all_filenames = []

        # Deserialize existing data
        if existing_dfs:
            dfs = [pd.read_json(s, orient="records") for s in existing_dfs]
        if existing_images:
            images = list(existing_images)

        obs_candidates = set()

        # Collect obs candidates from existing data
        for df in dfs:
            obs_candidates.update([c for c in df.columns if c not in ("x","y","cell_id")])

        if contents_list:
            all_filenames.extend(filenames)
            for contents, fname in zip(contents_list, filenames):
                try:
                    adata = parse_h5ad_from_contents(contents, fname)
                    df = adata_to_point_df(adata, obs_prop="cell_type")
                    dfs.append(df)
                    obs_candidates.update([c for c in df.columns if c not in ("x","y","cell_id")])
                    img = detect_he_image(adata, version="hires")
                    images.append(img if img is not None else None)
                except Exception as e:
                    tb = traceback.format_exc()
                    print(f"Error processing {fname}:\n{tb}")
                    return dash.no_update, dash.no_update, f"Failed: {e}", dash.no_update

            file_list_display = html.Ul([html.Li(f"Dataset {i+1}") for i in range(len(dfs))])
        # elif not existing_dfs:
            # fallback demo (only if no existing data)
            # import numpy as np
            # n=200
            # df = pd.DataFrame(np.random.rand(n,2)*1000, columns=["x","y"])
            # df["cell_type"] = np.random.choice(["A","B","C"], n)
            # df["cell_id"] = [f"C{i}" for i in range(n)]
            # dfs = [df]
            # images = [None]
            # file_list_display = "Using demo data (upload files to replace)"
            # obs_candidates = set(["cell_type"])
        else:
            # Keep existing data, no new upload
            file_list_display = html.Ul([html.Li(f"Dataset {i+1}") for i in range(len(dfs))])

        obs_options = [{"label":str(o),"value":str(o)} for o in sorted(obs_candidates)]
        if not obs_options:
            obs_options=[{"label":"cell_type", "value":"cell_type"}]

        # serialize dfs
        dfs_serial = [d.to_json(orient="records") for d in dfs]
        return dfs_serial, images, file_list_display, obs_options

    # Update hover coordinates store
    @app.callback(
        Output("hover-coords","data"),
        Input({"type":"compare-graph","index":ALL},"hoverData"),
    )
    def update_hover_coords(all_hover_data):
        for hd in all_hover_data:
            if hd and hd.get("points"):
                point = hd["points"][0]
                return {"x": point.get("x"), "y": point.get("y")}
        return None

    # render plots with crosshairs
    @app.callback(
        Output("plots-container","children"),
        Input("stored-dfs","data"),
        Input("stored-images","data"),
        Input("obs-prop-dropdown","value"),
        Input("opacity-slider","value"),
        Input("hover-coords","data"),
        Input("show-disagreement","value")
    )
    def render_plots(dfs_serial, images, obs_prop, opacity, hover_coords, show_disagreement):
        if not dfs_serial:
            return "No data"
        dfs = [pd.read_json(s, orient="records") for s in dfs_serial]

        # Compute disagreements if multiple datasets
        disagreement_map = None
        if len(dfs) > 1 and show_disagreement and "show" in show_disagreement:
            disagreement_map = compute_disagreements(dfs, obs_prop, tolerance=10)

        plots = []
        for i, df in enumerate(dfs):
            # Add disagreement indicator to dataframe
            if disagreement_map is not None:
                df_with_dis = df.copy()
                df_with_dis["disagreement"] = df_with_dis["cell_id"].map(
                    lambda cid: disagreement_map.get(cid, False)
                )
            else:
                df_with_dis = df

            fig = create_scatter(
                df_with_dis, obs_prop=obs_prop, title=f"Dataset {i+1}", 
                background_image=images[i], opacity=opacity,
                highlight_disagreement=disagreement_map is not None
            )
            fig.update_layout(hovermode='closest')

            # Add crosshair lines if hover coordinates exist
            if hover_coords and hover_coords.get("x") is not None and hover_coords.get("y") is not None:
                hover_x = hover_coords["x"]
                hover_y = hover_coords["y"]

                fig.add_shape(
                    type="line",
                    x0=hover_x, x1=hover_x,
                    y0=df["y"].min(), y1=df["y"].max(),
                    line=dict(color="red", width=1, dash="dash"),
                    layer="above"
                )

                fig.add_shape(
                    type="line",
                    x0=df["x"].min(), x1=df["x"].max(),
                    y0=hover_y, y1=hover_y,
                    line=dict(color="red", width=1, dash="dash"),
                    layer="above"
                )

            plots.append(html.Div(dcc.Graph(
                id={"type":"compare-graph","index":i},
                figure=fig,
                style={"flex":"0 0 420px"}
            )))
        return plots

    # New callback for disagreement visualization
    @app.callback(
        Output("disagreement-container","children"),
        Input("stored-dfs","data"),
        Input("obs-prop-dropdown","value"),
        Input("show-disagreement","value")
    )
    def render_disagreement_map(dfs_serial, obs_prop, show_disagreement):
        if not dfs_serial or len(dfs_serial) < 2:
            return None
        if not show_disagreement or "show" not in show_disagreement:
            return None
            
        dfs = [pd.read_json(s, orient="records") for s in dfs_serial]
        
        # Create disagreement heatmap
        disagreement_map = compute_disagreements(dfs, obs_prop, tolerance=10)
        
        # Create a visualization showing disagreement intensity
        # Merge all dataframes and compute disagreement score per location
        all_points = []
        for i, df in enumerate(dfs):
            df_copy = df.copy()
            df_copy["dataset"] = i
            all_points.append(df_copy)
        
        combined = pd.concat(all_points, ignore_index=True)
        
        # Count disagreements per spatial location
        disagreement_counts = {}
        for cid, has_dis in disagreement_map.items():
            if has_dis:
                for df in dfs:
                    if cid in df["cell_id"].values:
                        row = df[df["cell_id"] == cid].iloc[0]
                        coord = (round(row["x"], 1), round(row["y"], 1))
                        disagreement_counts[coord] = disagreement_counts.get(coord, 0) + 1
        
        if not disagreement_counts:
            return html.Div("No disagreements found", style={"fontStyle": "italic", "color": "gray"})
        
        # Create disagreement scatter plot
        dis_coords = list(disagreement_counts.keys())
        dis_x = [c[0] for c in dis_coords]
        dis_y = [c[1] for c in dis_coords]
        dis_intensity = [disagreement_counts[c] for c in dis_coords]
        
        import plotly.express as px
        fig = px.scatter(
            x=dis_x, y=dis_y, 
            color=dis_intensity,
            color_continuous_scale="Reds",
            title="Disagreement Heatmap (darker = more disagreement)",
            labels={"color": "Disagreement Count"}
        )
        fig.update_traces(marker=dict(size=8))
        fig.update_layout(
            height=400, width=600,
            xaxis=dict(scaleanchor="y", scaleratio=1),
            yaxis=dict(constrain="domain")
        )
        
        return html.Div([
            html.H3("Spatial Disagreement Map", style={"marginTop": "20px"}),
            dcc.Graph(figure=fig)
        ])

    # hover info - now shows data from all datasets at the hovered coordinates
    @app.callback(
        Output("hover-info","children"),
        Input({"type":"compare-graph","index":ALL},"hoverData"),
        State("stored-dfs","data"),
        State("obs-prop-dropdown","value")
    )
    def show_hover(all_hover_data, dfs_serial, obs_prop):
        if not dfs_serial:
            return "Upload data to begin."
        dfs = [pd.read_json(s, orient="records") for s in dfs_serial]

        # Find which graph was hovered and get coordinates
        hovered_idx, hovered_point = None, None
        for idx, hd in enumerate(all_hover_data):
            if hd and hd.get("points"):
                hovered_idx, hovered_point = idx, hd["points"][0]
                break

        if hovered_point is None:
            return "Hover over a point in any panel to compare across datasets."

        # Get the coordinates from the hovered point
        hover_x = hovered_point.get("x")
        hover_y = hovered_point.get("y")

        if hover_x is None or hover_y is None:
            return "Hover over a point in any panel to compare across datasets."

        # Find nearby cells in all datasets at the same coordinates
        tolerance = 10  # Distance tolerance for matching points
        rows = []
        rows.append(html.Div(
            f"Position: ({hover_x:.1f}, {hover_y:.1f})",
            style={"fontWeight":"bold", "marginBottom":"8px"})
        )

        for i, df in enumerate(dfs):
            # Find cells near the hovered coordinates
            nearby = df[
                ((df["x"] - hover_x).abs() < tolerance) &
                ((df["y"] - hover_y).abs() < tolerance)
            ].copy()

            if len(nearby) > 0:
                # Get the closest cell
                nearby["distance"] = ((nearby["x"] - hover_x)**2 + (nearby["y"] - hover_y)**2)**0.5
                closest = nearby.loc[nearby["distance"].idxmin()]
                val = closest.get(obs_prop, "<missing>")
                cell_id_nearby = closest.get("cell_id", "unknown")
                dist = closest["distance"]
                rows.append(html.Div(
                    f"Dataset {i+1}: {val} (cell: {cell_id_nearby}, dist: {dist:.1f})",
                    style={"backgroundColor": "lightblue" if i == hovered_idx else "white",
                           "padding": "4px", "marginBottom": "2px"}
                ))
            else:
                rows.append(html.Div(
                    f"Dataset {i+1}: No cell nearby",
                    style={"backgroundColor": "lightblue" if i == hovered_idx else "white",
                           "padding": "4px", "marginBottom": "2px", "fontStyle": "italic"}
                ))

        return html.Div(rows)

    return app

def compute_disagreements(dfs, obs_prop, tolerance=10):
    """
    Compute which cells have disagreements across datasets.
    Returns a dict mapping cell_id -> bool (True if disagreement exists)
    """
    if len(dfs) < 2:
        return {}
    
    disagreement_map = {}
    
    # For each cell in first dataset, find corresponding cells in other datasets
    base_df = dfs[0]
    for _, row in base_df.iterrows():
        cell_id = row["cell_id"]
        x, y = row["x"], row["y"]
        base_val = row.get(obs_prop)
        
        # Find matching cells in other datasets
        values = [base_val]
        for df in dfs[1:]:
            nearby = df[
                ((df["x"] - x).abs() < tolerance) &
                ((df["y"] - y).abs() < tolerance)
            ]
            if len(nearby) > 0:
                closest = nearby.iloc[0]
                values.append(closest.get(obs_prop))
        
        # Check if all values agree
        disagreement_map[cell_id] = len(set(values)) > 1
    
    return disagreement_map