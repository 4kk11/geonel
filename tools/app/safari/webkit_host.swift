// webkit_host.swift - one page in the WebKit of this Mac (WKWebView, the engine that Safari uses), driven by lines of JSON. It is no Safari: tools/app/safari/page.mjs says which of the two was used.
//   swiftc -O tools/app/safari/webkit_host.swift -o build/webkit_host      then one question a line on stdin, one answer a line on stdout: {"id": n, "ok": ..., "value" | "why": ...}
//   {do: "goto", url} {do: "eval", body, arg} {do: "mouse", kind, x, y, button, mods, clicks} {do: "wheel", x, y, dx, dy} {do: "key", kind, chars, plain, code, mods} {do: "text", text} {do: "shot", path, x, y, width, height} {do: "about"}
// Between them, by itself: {"event": "error" | "console" | "download" | "gone", ...}. The mouse and the keys are real NSEvents, given to the view of this program alone: nothing is sent to other programs, no permission is asked for.
import AppKit
import WebKit

let args = CommandLine.arguments, size = NSSize(width: args.count > 2 ? Double(args[1])! : 1440, height: args.count > 2 ? Double(args[2])! : 860), downloads = URL(fileURLWithPath: args.count > 3 ? args[3] : NSTemporaryDirectory())
let lock = NSLock()
func say(_ x: [String: Any]) { let d = (try? JSONSerialization.data(withJSONObject: x)) ?? Data("{\"event\":\"error\",\"text\":\"no JSON\"}".utf8); lock.lock(); FileHandle.standardOutput.write(d + Data("\n".utf8)); lock.unlock() }

// A window that is never the front one of the Mac, but looks so to its page (as in the test programs of WebKit), and lies outside the screens
final class Window: NSWindow { override var isKeyWindow: Bool { true }; override var isMainWindow: Bool { true }; override var canBecomeKey: Bool { true }; override func constrainFrameRect(_ r: NSRect, to s: NSScreen?) -> NSRect { r } }

// WebKit asks the system which buttons of the mouse are down (pointer events: e.buttons), not the event: here the answer is that of the events given
var pressed = 0
extension NSEvent { @objc class func geonel_pressed() -> Int { pressed } }
method_exchangeImplementations(class_getClassMethod(NSEvent.self, #selector(getter: NSEvent.pressedMouseButtons))!, class_getClassMethod(NSEvent.self, #selector(NSEvent.geonel_pressed))!)

final class Host: NSObject, NSApplicationDelegate, WKNavigationDelegate, WKDownloadDelegate, WKScriptMessageHandler {
  var window: Window!, web: WKWebView!, going: Any?, held = Set<Int>(), names: [ObjectIdentifier: URL] = [:]
  func applicationDidFinishLaunching(_ n: Notification) {
    let c = WKWebViewConfiguration(); c.websiteDataStore = .nonPersistent(); c.userContentController.add(self, name: "host")
    c.userContentController.addUserScript(WKUserScript(source: """
      { const say = (x) => webkit.messageHandlers.host.postMessage(x), keys = { n: 0 }; Object.defineProperty(window, "__keys", { value: keys });
        addEventListener("error", (e) => say({ event: "error", text: String(e.message), stack: String(e.error?.stack ?? "") })); addEventListener("unhandledrejection", (e) => say({ event: "error", text: String(e.reason), stack: String(e.reason?.stack ?? "") }));
        addEventListener("securitypolicyviolation", (e) => say({ event: "console", type: "error", text: `CSP: ${e.violatedDirective} ${e.blockedURI}` }));
        addEventListener("keydown", () => { ++keys.n; }, true);
        for (const k of ["error", "warn"]) { const f = console[k]; console[k] = (...a) => { say({ event: "console", type: k, text: a.map(String).join(" ") }); f.apply(console, a); }; } }
      """, injectionTime: .atDocumentStart, forMainFrameOnly: true))
    web = WKWebView(frame: NSRect(origin: .zero, size: size), configuration: c); web.navigationDelegate = self
    let far = NSScreen.screens.map { $0.frame.maxX }.max() ?? 4000
    window = Window(contentRect: NSRect(origin: NSPoint(x: far + 200, y: 0), size: size), styleMask: [.borderless], backing: .buffered, defer: false); window.contentView = web; window.acceptsMouseMovedEvents = true
    let off = NSSelectorFromString("_setWindowOcclusionDetectionEnabled:"); if web.responds(to: off) { typealias F = @convention(c) (AnyObject, Selector, Bool) -> Void; unsafeBitCast(web.method(for: off), to: F.self)(web, off, false) }   // (else a page that nobody sees is drawn once a second)
    window.orderBack(nil); window.makeFirstResponder(web)
    Thread.detachNewThread { while let l = readLine() { if let d = l.data(using: .utf8), let q = try? JSONSerialization.jsonObject(with: d) as? [String: Any] { DispatchQueue.main.async { self.answer(q) } } }; DispatchQueue.main.async { NSApp.terminate(nil) } }
    say(["event": "ready"])
  }
  func applicationDidBecomeActive(_ n: Notification) { say(["event": "error", "text": "the host came to the front: ended, so as not to take the keyboard from anybody", "stack": ""]); NSApp.terminate(nil) }
  func done(_ id: Any?, _ v: Any? = nil) { say(["id": id ?? 0, "ok": true, "value": v ?? NSNull()]) }
  func fail(_ id: Any?, _ why: String) { say(["id": id ?? 0, "ok": false, "why": why]) }
  func answer(_ q: [String: Any]) {
    let id = q["id"], num = { (k: String) -> Double in (q[k] as? NSNumber)?.doubleValue ?? 0 }, text = { (k: String) -> String in q[k] as? String ?? "" }
    var mods = NSEvent.ModifierFlags(); for m in q["mods"] as? [String] ?? [] { mods.insert(["Shift": .shift, "Alt": .option, "Meta": .command, "Control": .control][m] ?? []) }
    let time = ProcessInfo.processInfo.systemUptime, spot = NSPoint(x: num("x"), y: size.height - num("y"))
    switch text("do") {
    case "about": done(id, ["what": "WKWebView", "webkit": Bundle(for: WKWebView.self).infoDictionary?["CFBundleVersion"] as? String ?? "?", "system": ProcessInfo.processInfo.operatingSystemVersionString, "scale": window.backingScaleFactor])
    case "goto": going = id; guard let u = URL(string: text("url")) else { return fail(id, "no address") }; if u.isFileURL { web.loadFileURL(u, allowingReadAccessTo: u.deletingLastPathComponent()) } else { web.load(URLRequest(url: u)) }
    case "eval": web.callAsyncJavaScript(text("body"), arguments: ["arg": text("arg")], in: nil, in: .page) { r in switch r { case .success(let v): self.done(id, v); case .failure(let e): self.fail(id, (e as NSError).userInfo["WKJavaScriptExceptionMessage"] as? String ?? e.localizedDescription) } }
    case "mouse":
      let b = Int(num("button")), kind = text("kind"); if kind == "down" { held.insert(b) } else if kind == "up" { held.remove(b) }; pressed = (held.contains(0) ? 1 : 0) | (held.contains(2) ? 2 : 0) | (held.contains(1) ? 4 : 0)
      let drag = held.contains(0) ? NSEvent.EventType.leftMouseDragged : held.contains(2) ? .rightMouseDragged : held.contains(1) ? .otherMouseDragged : .mouseMoved
      let type: NSEvent.EventType = kind == "down" ? [.leftMouseDown, .otherMouseDown, .rightMouseDown][b] : kind == "up" ? [.leftMouseUp, .otherMouseUp, .rightMouseUp][b] : drag
      guard let e = NSEvent.mouseEvent(with: type, location: spot, modifierFlags: mods, timestamp: time, windowNumber: window.windowNumber, context: nil, eventNumber: 0, clickCount: kind == "move" ? 0 : max(1, Int(num("clicks"))), pressure: held.isEmpty ? 0 : 1) else { return fail(id, "no event") }
      switch type { case .leftMouseDown: web.mouseDown(with: e); case .leftMouseUp: web.mouseUp(with: e); case .rightMouseDown: web.rightMouseDown(with: e); case .rightMouseUp: web.rightMouseUp(with: e); case .otherMouseDown: web.otherMouseDown(with: e); case .otherMouseUp: web.otherMouseUp(with: e)
      case .leftMouseDragged: web.mouseDragged(with: e); case .rightMouseDragged: web.rightMouseDragged(with: e); case .otherMouseDragged: web.otherMouseDragged(with: e); default: let by = NSSelectorFromString("_simulateMouseMove:"); if web.responds(to: by) { web.perform(by, with: e) } else { web.mouseMoved(with: e) } }
      let after = NSSelectorFromString("_doAfterProcessingAllPendingMouseEvents:"); if web.responds(to: after) { let f: @convention(block) () -> Void = { self.done(id) }; web.perform(after, with: f) } else { done(id) }
    case "wheel":
      guard let g = CGEvent(scrollWheelEvent2Source: nil, units: .pixel, wheelCount: 2, wheel1: Int32(-num("dy")), wheel2: Int32(-num("dx")), wheel3: 0) else { return fail(id, "no event") }
      g.location = CGPoint(x: spot.x, y: (NSScreen.screens.first?.frame.height ?? 0) - spot.y); g.flags = CGEventFlags(rawValue: UInt64(mods.rawValue)); guard let e = NSEvent(cgEvent: g) else { return fail(id, "no event") }; web.scrollWheel(with: e); done(id)
    case "key":
      let kind = text("kind"), code = UInt16(num("code")); guard let e = NSEvent.keyEvent(with: kind == "flags" ? .flagsChanged : kind == "down" ? .keyDown : .keyUp, location: .zero, modifierFlags: mods, timestamp: time, windowNumber: window.windowNumber, context: nil, characters: text("chars"), charactersIgnoringModifiers: text("plain"), isARepeat: false, keyCode: code) else { return fail(id, "no event") }
      if window.firstResponder !== web { window.makeFirstResponder(web) }
      if kind == "flags" { web.flagsChanged(with: e) } else if kind == "up" { web.keyUp(with: e) } else if !(mods.contains(.command) && web.performKeyEquivalent(with: e)) { web.keyDown(with: e) }
      done(id)
    case "text": (web as Any as? NSTextInputClient)?.insertText(text("text"), replacementRange: NSRange(location: NSNotFound, length: 0)); done(id)
    case "shot":
      let o = WKSnapshotConfiguration(); o.afterScreenUpdates = true; if num("width") > 0 { o.rect = NSRect(x: num("x"), y: num("y"), width: num("width"), height: num("height")) }
      web.takeSnapshot(with: o) { i, e in guard let t = i?.tiffRepresentation, let p = NSBitmapImageRep(data: t)?.representation(using: .png, properties: [:]) else { return self.fail(id, e?.localizedDescription ?? "no picture") }; do { try p.write(to: URL(fileURLWithPath: text("path"))); self.done(id) } catch { self.fail(id, error.localizedDescription) } }
    default: fail(id, "what?")
    }
  }
  func userContentController(_ c: WKUserContentController, didReceive m: WKScriptMessage) { if let d = m.body as? [String: Any] { say(d) } }
  func webView(_ w: WKWebView, didFinish n: WKNavigation!) { if let g = going { going = nil; done(g) } }
  func webView(_ w: WKWebView, didFail n: WKNavigation!, withError e: Error) { if let g = going { going = nil; fail(g, e.localizedDescription) } }
  func webView(_ w: WKWebView, didFailProvisionalNavigation n: WKNavigation!, withError e: Error) { if let g = going { going = nil; fail(g, e.localizedDescription) } }
  func webViewWebContentProcessDidTerminate(_ w: WKWebView) { say(["event": "gone"]); if let g = going { going = nil; fail(g, "the process of the page ended") } }
  func webView(_ w: WKWebView, decidePolicyFor a: WKNavigationAction, decisionHandler h: @escaping (WKNavigationActionPolicy) -> Void) { h(a.shouldPerformDownload ? .download : .allow) }
  func webView(_ w: WKWebView, navigationAction a: WKNavigationAction, didBecome d: WKDownload) { d.delegate = self }
  func download(_ d: WKDownload, decideDestinationUsing r: URLResponse, suggestedFilename f: String, completionHandler h: @escaping (URL?) -> Void) { let u = downloads.appendingPathComponent("\(UUID().uuidString)-\(f)"); names[ObjectIdentifier(d)] = u; h(u) }
  func downloadDidFinish(_ d: WKDownload) { let u = names.removeValue(forKey: ObjectIdentifier(d)); say(["event": "download", "path": u?.path ?? "", "name": String(u?.lastPathComponent.dropFirst(37) ?? "")]) }
  func download(_ d: WKDownload, didFailWithError e: Error, resumeData: Data?) { say(["event": "error", "text": "download: \(e.localizedDescription)", "stack": ""]) }
}
// (.prohibited: it can never come to the front, so that whoever works at this Mac keeps the keyboard. With .accessory it did, for some seconds)
let app = NSApplication.shared, host = Host(); app.setActivationPolicy(.prohibited); app.delegate = host; app.run()
