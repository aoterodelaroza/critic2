// Copyright (c) 2015-2022 Alberto Otero de la Roza <aoterodelaroza@gmail.com>,
// Ángel Martín Pendás <angel@fluor.quimica.uniovi.es> and Víctor Luaña
// <victor@fluor.quimica.uniovi.es>.
//
// critic2 is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by
// the Free Software Foundation, either version 3 of the License, or
// (at
// your option) any later version.
//
// critic2 is distributed in the hope that it will be useful,
// but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
// GNU General Public License for more details.
//
// You should have received a copy of the GNU General Public License
// along with this program.  If not, see
// <http://www.gnu.org/licenses/>.

#ifndef CIMPLOT_INCLUDED
#define CIMPLOT_INCLUDED

#include "../cimgui/cimgui.h"

// types
typedef int ImPlotFlags;
typedef int ImPlotAxisFlags;
typedef int ImPlotLineFlags;
typedef int ImPlotStairsFlags;
typedef int ImPlotLegendFlags;
typedef int ImPlotLocation;
typedef int ImPlotMarker;
typedef int ImPlotScale;
typedef int ImPlotCond;
typedef int ImPlotDragToolFlags;

// prototypes
CIMGUI_API ImPlotContext* ipCreateContext();
CIMGUI_API void ipDestroyContext(ImPlotContext* ctx);
CIMGUI_API bool ipBeginPlot(const char* title_id, const ImVec2 size, ImPlotFlags flags);
CIMGUI_API void ipEndPlot();
CIMGUI_API void ipSetupAxisFormat(ImAxis axis, const char* fmt);
CIMGUI_API void ipSetupAxisTicks(ImAxis axis, double v_min, double v_max, int n_ticks);
CIMGUI_API void ipSetupAxisScale(ImAxis axis, ImPlotScale scale);
CIMGUI_API void ipSetupAxisLimits(ImAxis axis, double v_min, double v_max, ImPlotCond cond);
CIMGUI_API bool ipDragLineX(int id, double* x, const ImVec4 col, float thickness, ImPlotDragToolFlags flags);
CIMGUI_API bool ipDragLineY(int id, double* y, const ImVec4 col, float thickness, ImPlotDragToolFlags flags);
CIMGUI_API bool ipDragPoint(int id, double* x, double* y, const ImVec4 col, float size, ImPlotDragToolFlags flags);
CIMGUI_API void ipPlotToPixels(double x, double y, ImAxis x_axis, ImAxis y_axis, float *px, float *py);
CIMGUI_API void ipSampleColormap(float t, ImPlotColormap cmap, ImVec4 *out);
CIMGUI_API void ipSetupAxisTicksValues(ImAxis axis, const double* values, int n_ticks, bool keep_default);
CIMGUI_API void ipSetupAxes(const char* x_label, const char* y_label, ImPlotAxisFlags x_flags, ImPlotAxisFlags y_flags);
CIMGUI_API void ipSetupAxis(ImAxis axis, const char* label, ImPlotAxisFlags flags);
CIMGUI_API void ipSetAxes(ImAxis x_axis, ImAxis y_axis);
CIMGUI_API void ipSetupLegend(ImPlotLocation location, ImPlotLegendFlags flags);
CIMGUI_API void ipPlotLine(const char* label_id, const double* xs, const double* ys, int count, ImPlotLineFlags flags, int offset);
CIMGUI_API void ipPlotStairs(const char* label_id, const double* xs, const double* ys, int count, ImPlotStairsFlags flags, int offset);
CIMGUI_API void ipPlotScatter(const char* label_id, const double* xs, const double* ys, int count, ImPlotScatterFlags flags, int offset);
CIMGUI_API void ipGetPlotCurrentLimits(double *xmin,double *xmax,double *ymin,double *ymax);
CIMGUI_API void ipSetNextLineStyle(const ImVec4 col, float weight);
CIMGUI_API void ipSetNextFillStyle(const ImVec4 col, float alpha);
CIMGUI_API void ipSetNextMarkerStyle(ImPlotMarker marker, float size, const ImVec4 fill, float weight, const ImVec4 outline);
CIMGUI_API void ipColormapScale(const char* label, double scale_min, double scale_max, const ImVec2 size, const char* format, ImPlotColormap cmap);
CIMGUI_API void ipGetPlotMousePos(double *x, double *y);
CIMGUI_API bool ipIsPlotHovered();
CIMGUI_API void ipShowDemoWindow(bool* p_open);
CIMGUI_API void* ipPrintContextCreate(float fontsize, float scale, float bakemax, const char* ttf85,
                                      const ImWchar* ranges, const char* glsl);
CIMGUI_API void ipPrintFrameBegin(void* pc, float width, float height);
CIMGUI_API ImDrawData* ipPrintFrameEnd();
CIMGUI_API void ipPrintContextDestroy(void* pc);

#endif //CIMPLOT_INCLUDED
