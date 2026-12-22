/* graphics_layout.h -- PlotRange[g], AbsoluteOptions, and the layout heads
 * GraphicsRow / GraphicsColumn / GraphicsGrid / GraphicsArray, all built on
 * the shared option layer (graphics_options.h).  See graphics_layout.c. */
#ifndef MATHILDA_GRAPHICS_LAYOUT_H
#define MATHILDA_GRAPHICS_LAYOUT_H

#include "expr.h"

Expr* builtin_plotrange_of(Expr* res);
Expr* builtin_absoluteoptions(Expr* res);
Expr* builtin_graphicsrow(Expr* res);
Expr* builtin_graphicscolumn(Expr* res);
Expr* builtin_graphicsgrid(Expr* res);
Expr* builtin_graphicsarray(Expr* res);

#endif /* MATHILDA_GRAPHICS_LAYOUT_H */
