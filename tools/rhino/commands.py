# Rhino commands run from a script, also those that want a curve or an edge picked with the mouse. To be read by a script that tools/rhino/mac_rhino.py runs:
#   exec(open(D+'../../tools/rhino/commands.py').read())
# run(text, picks) gives the text to the command line and presses the mouse at the places of `picks` (points of the model, seen in `view`), one after the other, each as soon as the command
# waits; then Enter as often as `enter` says. Afterwards Esc, if it still waits. The presses are events handed to the window of this Rhino itself: the pointer does not move, nothing comes to the front.
# Its names (P, V, N, I, App, Doc, main, window, press, key ...) are to be left alone by the script that reads it: without N no key and no press gets through.
# It gives back what the command said, and `made`: the objects that were not there before. For a document of ours only: clear() empties it.
import Rhino, System, clr, threading, time
import Rhino.Geometry as G
clr.AddReference('Microsoft.macOS')
import AppKit, CoreGraphics, Foundation
P=G.Point3d; V=G.Vector3d; App=Rhino.RhinoApp; Doc=Rhino.RhinoDoc.ActiveDoc
def main(f): NSApp.BeginInvokeOnMainThread(System.Action(f))
def show(name='Top',box=None):
    v=[v for v in Doc.Views if v.ActiveViewport.Name==name][0]; Doc.Views.ActiveView=v
    if box is not None: v.ActiveViewport.ZoomBoundingBox(box)
    Doc.Views.Redraw(); App.Wait(); return v
def screen(v,p):   # from the top left of the first screen
    q=v.ActiveViewport.WorldToClient(P(*p)); r=v.ScreenRectangle; b=v.Bounds; return r.X+q.X*r.Width/b.Width, r.Y+q.Y*r.Height/b.Height
N=lambda v: float(v.ToString()); I=lambda v: System.IntPtr(v); PLAIN=System.Enum.ToObject(clr.GetClrType(AppKit.NSEventModifierMask),0); NSApp=AppKit.NSApplication.SharedApplication
def window(): return max((w for w in NSApp.DangerousWindows if w.IsVisible),key=lambda w: N(w.Frame.Width))   # that of the document
def now(): return Foundation.NSProcessInfo.ProcessInfo.SystemUptime
def press(x,y,part):
    w=window(); f=w.Frame; at=CoreGraphics.CGPoint(x-N(f.X),N(AppKit.NSScreen.Screens[0].Frame.Height)-y-N(f.Y)); T=AppKit.NSEventType
    E=lambda t: AppKit.NSEvent.MouseEvent(t,at,PLAIN,now(),w.WindowNumber,None,I(0),I(0 if t==T.MouseMoved else 1),1.0)
    v=w.ContentView.HitTest(at); hits.append(v.GetType().ToString()+' '+str(v.Class.Name)); 
    if part==0: v.MouseMoved(E(T.MouseMoved))
    elif part==1: NSApp.PostEvent(E(T.LeftMouseUp),False); v.MouseDown(E(T.LeftMouseDown))
    elif part==2: v.MouseUp(E(T.LeftMouseUp))   # to the view itself: a window behind others swallows the first press
def key(code,text,w=None):
    for t in (AppKit.NSEventType.KeyDown,AppKit.NSEventType.KeyUp): NSApp.PostEvent(AppKit.NSEvent.KeyEvent(t,CoreGraphics.CGPoint(0,0),PLAIN,now(),(w or window()).WindowNumber,None,text,text,False,code),False)
def history(): App.Wait(); return App.CommandHistoryWindowText
trouble=[]; hits=[]
def run(text,picks=(),view=None,enter=0,wait=0.7,quiet=False):
    n=len(history()); had={o.Id for o in Doc.Objects}; over=threading.Event(); places=[screen(view,p) for p in picks]
    def guard(f):
        try: f()
        except Exception as e: trouble.append(str(e))
    def first():   # where two things lie under the press Rhino asks which, in a window that stops all else: the first
        if NSApp.ModalWindow is not None: trouble.append('asked which: the first'); key(36,'\r',NSApp.ModalWindow)
    def hand():
        for x,y in places:
            if over.wait(wait): return
            for k in range(3): main(lambda x=x,y=y,k=k: guard(lambda: press(x,y,k))); time.sleep(0.15)
            if over.wait(0.3): return
            main(lambda: guard(first))
        for i in range(enter):
            if over.wait(wait): return
            main(lambda: guard(lambda: key(36,'\r')))
        for i in range(6):
            if over.wait(2.0): return
            trouble.append('Esc'); main(lambda: guard(lambda: key(53,'\x1b',NSApp.ModalWindow)))
    t=threading.Thread(target=hand); t.start()
    try: ok=App.RunScript(text,True)
    finally: over.set(); t.join()
    said=history()[n:].strip(); made=[o for o in Doc.Objects if o.Id not in had]
    if not quiet: print('  >',text,'->',ok,'| made',len(made),('| '+'; '.join(trouble)) if trouble else '')
    if not quiet and (not ok or trouble): print('    '+said.replace('\n','\n    '))
    if quiet and trouble: print('    ('+'; '.join(trouble)+')')
    trouble.clear(); return said,made
def clear():
    Doc.Objects.UnselectAll(); [Doc.Objects.Delete(o,True) for o in list(Doc.Objects)]
def add(g):
    i=Doc.Objects.Add(g); return i
