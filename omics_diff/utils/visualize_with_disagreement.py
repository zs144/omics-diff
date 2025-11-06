import plotly.express as px
import plotly.graph_objects as go
from . import constants

def create_scatter(df, obs_prop="cell_type", title="Dataset", background_image=None, opacity=0.8, highlight_disagreement=False):
    """
    Create Plotly scatter plot for one dataset with optional background image.
    """
    if highlight_disagreement and "disagreement" in df.columns:
        # Separate agreeing and disagreeing points
        df_agree = df[~df["disagreement"]]
        df_disagree = df[df["disagreement"]]

        fig = go.Figure()

        # Add agreeing points
        for val in df_agree[obs_prop].unique():
            subset = df_agree[df_agree[obs_prop] == val]
            fig.add_trace(go.Scatter(
                x=subset["x"], y=subset["y"],
                mode="markers",
                name=str(val),
                marker=dict(size=3, opacity=opacity),
                customdata=subset[["cell_id", obs_prop]].values,
                hovertemplate="<b>%{customdata[1]}</b><br>x: %{x}<br>y: %{y}<extra></extra>"
            ))

        # Add disagreeing points with red outline
        for val in df_disagree[obs_prop].unique():
            subset = df_disagree[df_disagree[obs_prop] == val]
            fig.add_trace(go.Scatter(
                x=subset["x"], y=subset["y"],
                mode="markers",
                name=f"{val} (⚠️)",
                marker=dict(size=5, opacity=opacity, line=dict(width=2, color="red")),
                customdata=subset[["cell_id", obs_prop]].values,
                hovertemplate="<b>%{customdata[1]} ⚠️ DISAGREEMENT</b><br>x: %{x}<br>y: %{y}<extra></extra>"
            ))

        fig.update_layout(title=title)
    else:
        fig = px.scatter(
            df, x="x", y="y", color=obs_prop, title=title,
            custom_data=["cell_id", obs_prop]
        )
        fig.update_traces(marker=dict(size=3, opacity=opacity, line=dict(width=0)))

    fig.update_layout(
        height=550,
        width=450,
        margin=dict(l=10,r=10,t=30,b=10),
        xaxis=dict(scaleanchor="y", scaleratio=1),
        yaxis=dict(constrain="domain"),
        legend=dict(
            orientation="h",
            yanchor="bottom",
            y=-0.15,
            xanchor="center",
            x=0.48,
            bgcolor="rgba(255,255,255,0.9)",
            bordercolor="lightgray",
            borderwidth=1,
            maxheight=0.1,
            itemsizing="constant",
            font=dict(size=8),
            itemwidth=30,
            tracegroupgap=0,
        )
    )

    if background_image:
        x_min, x_max = df["x"].min(), df["x"].max()
        y_min, y_max = df["y"].min(), df["y"].max()

        fig.add_layout_image(
            dict(
                source=background_image,
                xref="x", yref="y",
                x=x_min,
                y=y_max,
                sizex=x_max - x_min,
                sizey=y_max - y_min,
                sizing="stretch",
                opacity=0.5,
                layer="below"
            )
        )
    return fig


def get_config_colormap(name="colormap_coloncatlas_98"):
    cmap = None

    if name == "colormap_coloncatlas_98":
        cmap = constants.colormap_coloncatlas_98
    elif name == "colormap_coloncatlas_98_light":
        cmap = constants.colormap_coloncatlas_98_light
    elif name == "colormap_coloncatlas_98_dark":
        cmap = constants.colormap_coloncatlas_98_dark
    elif name == "colormap_crc98_ct_group":
        cmap = constants.colormap_crc98_ct_group
    return cmap